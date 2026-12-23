#pragma once

// Keep the callback type visible to the GPU compiler. The Picard sweep
// instantiates device lambdas in the same template as this callback.
template<typename KeyType, typename RealType, typename ElementTag, class Operators>
struct ProjectionMomentum
{
    NSStepper<KeyType, RealType, ElementTag>& s;
    Operators& ops;
    RealType dt, rho;
    bool dbg;

    void operator()() const
    {
        ops.predict(s, dt, rho);
        if (dbg)
        {
            RealType KE_star      = keOwned<KeyType, RealType, ElementTag>(s, s.d_uStar, s.d_vStar, s.d_wStar);
            RealType div_star_max = 0, div_star_rms = 0;
            divMaxAndRmsOwned<KeyType, RealType, ElementTag>(s, s.d_uStar, s.d_vStar, s.d_wStar, div_star_max, div_star_rms);
            if (s.rank == 0)
                std::cout << "    [ns-dbg PRED ] KE*=" << KE_star
                          << " |u*|max="    << maxAbsOwned(s.d_uStar, s.nodeCount)
                          << " |gP|max="    << maxAbsOwned(s.d_gradPx, s.nodeCount)
                          << " div(u*)max=" << div_star_max
                          << " div(u*)rms=" << div_star_rms << "\n";
        }

        ops.diffuse(s, dt);
        if (dbg)
        {
            RealType KE_ss      = keOwned<KeyType, RealType, ElementTag>(s, s.d_uStarStar, s.d_vStarStar, s.d_wStarStar);
            RealType div_ss_max = 0, div_ss_rms = 0;
            divMaxAndRmsOwned<KeyType, RealType, ElementTag>(s, s.d_uStarStar, s.d_vStarStar, s.d_wStarStar, div_ss_max, div_ss_rms);
            if (s.rank == 0)
                std::cout << "    [ns-dbg DIFF ] KE**=" << KE_ss
                          << " |u**|max="    << maxAbsOwned(s.d_uStarStar, s.nodeCount)
                          << " div(u**)max=" << div_ss_max
                          << " div(u**)rms=" << div_ss_rms
                          << " cg_uvw="      << s.lastUIters << "/" << s.lastVIters << "/" << s.lastWIters << "\n";
        }
    }
};

// Included after the selected stepper has defined its GPU operators and
// iteration policy. Both paths snapshot the old velocity before any correction.
template<typename KeyType, typename RealType, typename ElementTag, class Operators>
void runNsStep(NSStepper<KeyType, RealType, ElementTag>& s, RealType dt, RealType nu, RealType rho, Operators& ops)
{
    if constexpr (requires { prepareProjection(s, dt); }) prepareProjection(s, dt);
    s.nuCached = nu;
    bool dbg = (g_nsDebugStepsLeft > 0);

    // ENTRY: state of u^n, p^n before the step.
    // IMPORTANT: keOwned / divMaxAndRmsOwned / computeWeightedL2Norm all do an
    // MPI_Allreduce internally. They MUST be called on EVERY rank or the
    // collective deadlocks. Compute on all ranks; print only on rank 0.
    // (maxAbsOwned is a local thrust reduce -- no collective -- so it can stay
    // inside the rank-0 print.)
    if (dbg)
    {
        RealType KE_n      = keOwned<KeyType, RealType, ElementTag>(s, s.d_u, s.d_v, s.d_w);
        RealType div_n_max = 0, div_n_rms = 0;
        divMaxAndRmsOwned<KeyType, RealType, ElementTag>(s, s.d_u, s.d_v, s.d_w, div_n_max, div_n_rms);
        if (s.rank == 0)
            std::cout << "    [ns-dbg ENTRY] KE_n=" << std::scientific << std::setprecision(6) << KE_n
                      << " |u_n|max=" << maxAbsOwned(s.d_u, s.nodeCount)
                      << " |p_n|max=" << maxAbsOwned(s.d_p, s.nodeCount)
                      << " div(u_n)max=" << div_n_max
                      << " div(u_n)rms=" << div_n_rms << "\n";
    }

    momentumSweeps(s, ProjectionMomentum<KeyType, RealType, ElementTag, Operators>{s, ops, dt, rho, dbg});

    // An outlet or a stabilised pressure iteration can overwrite u inside
    // projectPressure. Save u^n just once, before the first such write.
    auto copyHistory = [](const auto& src, auto& dst) {
        if (src.size()) cudaCheckCall(cudaMemcpyAsync(dst.data(), src.data(), src.size() * sizeof(RealType),
                                                      cudaMemcpyDeviceToDevice, 0));
    };
    if (s.useBdf2
        && s.d_u_nm1.size() == s.d_u.size()
        && s.d_v_nm1.size() == s.d_v.size()
        && s.d_w_nm1.size() == s.d_w.size())
    {
        copyHistory(s.d_u, s.d_u_nm1);
        copyHistory(s.d_v, s.d_v_nm1);
        copyHistory(s.d_w, s.d_w_nm1);
    }

    const bool finalCorrection = projectPressure(s, dt, rho, ops);
    if (dbg && s.rank == 0)
    {
        std::cout << "    [ns-dbg POIS ] |phi|max=" << maxAbsOwned(s.d_phi, s.nodeCount)
                  << " cg_p=" << s.lastPressureIters << "\n";
    }

    if constexpr (requires { checkPressureModes(s); }) checkPressureModes(s);
    if (finalCorrection) applyProjectionCorrection(s, dt, rho, ops);
    if (dbg)
    {
        RealType KE_np1 = keOwned<KeyType, RealType, ElementTag>(s, s.d_u, s.d_v, s.d_w);   // collective: all ranks
        if (s.rank == 0)
        {
            std::cout << "    [ns-dbg CORR ] KE_(n+1)=" << KE_np1
                      << " |u_(n+1)|max=" << maxAbsOwned(s.d_u, s.nodeCount)
                      << " |p_(n+1)|max=" << maxAbsOwned(s.d_p, s.nodeCount)
                      << " div_max=" << s.lastDivMax << "\n";
            std::cout << std::defaultfloat;
        }
    }

    // BDF2 advection-history shuffle + bootstrap promotion.
    //   step 0  (BDF1): produces N(u^0) in advN. Save -> advNm1 for step 1.
    //   step >=1 (BDF2): produces N(u^n) in advN. Save -> advNm1 for step n+1.
    // After the shuffle advance bdfStep so the NEXT runNsStep call uses BDF2.
    if (s.useBdf2
        && s.d_advU_n.size() == s.nodeCount
        && s.d_advU_nm1.size() == s.nodeCount
        && s.d_advV_n.size() == s.nodeCount && s.d_advV_nm1.size() == s.nodeCount
        && s.d_advW_n.size() == s.nodeCount && s.d_advW_nm1.size() == s.nodeCount)
    {
        copyHistory(s.d_advU_n, s.d_advU_nm1);
        copyHistory(s.d_advV_n, s.d_advV_nm1);
        copyHistory(s.d_advW_n, s.d_advW_nm1);
        if (s.bdfStep < 1) s.bdfStep = 1;
    }

    if (g_nsDebugStepsLeft > 0) --g_nsDebugStepsLeft;
}

template<typename KeyType, typename RealType, typename ElementTag = HexTag>
void runNsStep(NSStepper<KeyType, RealType, ElementTag>& s, RealType dt, RealType nu, RealType rho)
{
    mars::fem::ProjectionOperators ops;
    runNsStep(s, dt, nu, rho, ops);
}
