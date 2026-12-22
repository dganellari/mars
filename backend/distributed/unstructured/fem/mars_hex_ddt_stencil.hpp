#pragma once

#include <cassert>
#include <cstddef>
#include <cstdint>

#if defined(__CUDACC__) || defined(__HIPCC__)
#define MARS_DDT_INLINE __device__ inline
#else
#define MARS_DDT_INLINE inline
#endif

namespace mars::fem
{
inline constexpr int hexDdtMaxFaces = 48;

// At a velocity node i, D M^-1 D^T couples every pair of pressure rows
// touched by D[:,i], even when they belong to different elements.
template<class KeyType>
struct HexDdtStencil
{
    const KeyType* conn[8];
    const KeyType* offsets;
    const KeyType* elements;
    const int* dof;

    MARS_DDT_INLINE bool fits(size_t i) const
    {
        return offsets[i + 1] - offsets[i] <= KeyType(hexDdtMaxFaces / 3);
    }

    // The sizing pass checks fits() before either emission or assembly.
    template<class Visit>
    MARS_DDT_INLINE void faces(size_t i, const int* lr, Visit visit) const
    {
        assert(fits(i));
        constexpr int incident[8][3] = {{0,3,8}, {0,1,9}, {1,2,10}, {2,3,11},
                                        {4,7,8}, {4,5,9}, {5,6,10}, {6,7,11}};
        for (KeyType j = offsets[i]; j < offsets[i + 1]; ++j)
        {
            KeyType e = elements[j];
            int corner = -1;
            for (int k = 0; k < 8; ++k)
                if (conn[k][e] == KeyType(i)) corner = k;
            if (corner < 0) continue;

            for (int f : incident[corner])
            {
                bool left = lr[2 * f] == corner;
                int opposite = left ? lr[2 * f + 1] : lr[2 * f];
                KeyType other = conn[opposite][e];
                visit(other, size_t(e) * 12 + f, left ? 1 : -1);
            }
        }
    }

    // Repeated edges and periodic aliases need only one slot per local DOF.
    MARS_DDT_INLINE int support(size_t i, const int* lr, int* ids) const
    {
        if (dof[i] < 0) return 0;
        if (!fits(i)) return -1;
        ids[0] = dof[i];
        int count = 1;
        faces(i, lr, [&](KeyType other, size_t, int) {
            int id = dof[other];
            if (id < 0) return;
            for (int j = 0; j < count; ++j)
                if (ids[j] == id) return;
            ids[count++] = id;
        });
        return count;
    }

    // The owned-velocity assembly misses a diagonal term for each ghost
    // velocity j adjacent to pressure row i. Sum the area pieces on (i,j)
    // before squaring. Each contributing element contains the owned node i.
    template<class RealType>
    MARS_DDT_INLINE RealType ghostDiagonal(size_t i, const int* lr, const uint8_t* owned,
                                            const RealType* mass, const RealType* ax,
                                            const RealType* ay, const RealType* az) const
    {
        RealType sum = 0;
        faces(i, lr, [&](KeyType j, size_t a, int sa) {
            if (owned[j] == 1 || !(mass[j] > 0)) return;
            RealType cross = 0;
            faces(i, lr, [&](KeyType k, size_t b, int sb) {
                if (k == j) cross += RealType(sa * sb) * (ax[a]*ax[b] + ay[a]*ay[b] + az[a]*az[b]);
            });
            sum += cross / mass[j];
        });
        return RealType(0.25) * sum;
    }

    // Each sub-control surface contributes half its oriented area to
    // each endpoint velocity. Keep repeated faces in the numerical sum.
    template<class RealType, class Add>
    MARS_DDT_INLINE void assemble(size_t i, const int* lr, const uint8_t* owned, int ownedDofs,
                                  const RealType* mass, const RealType* ax, const RealType* ay,
                                  const RealType* az, Add add) const
    {
        int row = dof[i];
        if (owned[i] != 1 || row < 0 || row >= ownedDofs || !(mass[i] > 0)) return;
        RealType inv = RealType(1) / mass[i];
        struct Face
        {
            int column, otherRow, sign;
            RealType x, y, z;
        };
        Face face[hexDdtMaxFaces];
        int count = 0;
        faces(i, lr, [&](KeyType other, size_t f, int sign) {
            int col = dof[other];
            int r = owned[other] == 1 && col < ownedDofs ? col : -1;
            face[count++] = {col, r, sign, ax[f], ay[f], az[f]};
        });
        for (int g = 0; g < count; ++g)
        {
            const auto& a = face[g];
            for (int f = 0; f < count; ++f)
            {
                const auto& b = face[f];
                RealType dot = a.x*b.x + a.y*b.y + a.z*b.z;
                RealType value = RealType(a.sign * b.sign) * (RealType(0.25) * dot * inv);
                add(row, row, value);
                if (b.column >= 0) add(row, b.column, -value);
                if (a.otherRow >= 0)
                {
                    add(a.otherRow, row, -value);
                    if (b.column >= 0) add(a.otherRow, b.column, value);
                }
            }
        }
    }
};
} // namespace mars::fem

#undef MARS_DDT_INLINE
