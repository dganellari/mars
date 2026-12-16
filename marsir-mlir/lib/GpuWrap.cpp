// --mir-gpu-wrap: move a func.func marked {mir.kernel} into a gpu.module as a
// gpu.func kernel. This is the last step of the tet pipeline, where the operator
// arrives as a bufferized, batched func.func rather than as a gpu.func from the
// hex emitter:
//
//   mir  -> --convert-mir-to-linalg
//        -> one-shot-bufferize + buffer-results-to-out-params   (memrefs, DPS)
//        -> --mir-batch-elements                                (warp per element)
//        -> --mir-gpu-wrap                                      (a real kernel)
//
// The marker is an attribute rather than "any function that uses gpu.block_id",
// so that wrapping stays something the caller asks for.

#include "mir/MirPasses.h"
#include "mir/Target.h"
#include "mir/ViewTypes.h"

#include "mlir/Dialect/Arith/IR/Arith.h"
#include "mlir/Dialect/Func/IR/FuncOps.h"
#include "mlir/Dialect/GPU/IR/GPUDialect.h"
#include "mlir/Dialect/MemRef/IR/MemRef.h"
#include "mlir/IR/Builders.h"
#include "mlir/IR/BuiltinOps.h"
#include "mlir/Pass/Pass.h"
#include "llvm/Support/MathExtras.h"

using namespace mlir;

namespace {

constexpr StringLiteral kKernelAttr = "mir.kernel";
constexpr StringLiteral kWorkgroupAttr = "mir.workgroup";
constexpr StringLiteral kModuleName = "mir_kernels";

struct GpuWrapPass : public PassWrapper<GpuWrapPass, OperationPass<ModuleOp>> {
  MLIR_DEFINE_EXPLICIT_INTERNAL_INLINE_TYPE_ID(GpuWrapPass)

  GpuWrapPass() = default;
  GpuWrapPass(const GpuWrapPass &other) : PassWrapper(other) {}
  Option<int> maxnreg{*this, "maxnreg", llvm::cl::desc("NVVM register cap on each kernel (0: none)"),
                      llvm::cl::init(0)};

  StringRef getArgument() const final { return "mir-gpu-wrap"; }
  StringRef getDescription() const final {
    return "Move each func.func marked {mir.kernel} into a gpu.module as a "
           "gpu.func kernel";
  }
  void getDependentDialects(DialectRegistry &registry) const override {
    registry.insert<arith::ArithDialect, gpu::GPUDialect, func::FuncDialect, memref::MemRefDialect>();
  }

  void runOnOperation() override {
    ModuleOp mod = getOperation();
    SmallVector<func::FuncOp> marked;
    for (auto f : mod.getOps<func::FuncOp>())
      if (f->hasAttr(kKernelAttr))
        marked.push_back(f);
    if (marked.empty())
      return;

    OpBuilder b(mod.getBodyRegion());
    b.setInsertionPointToEnd(mod.getBody());

    // Reuse the gpu.module if a previous run (or the hex path) already made one.
    gpu::GPUModuleOp gmod;
    for (auto m : mod.getOps<gpu::GPUModuleOp>())
      if (m.getName() == kModuleName) {
        gmod = m;
        break;
      }
    if (!gmod)
      gmod = b.create<gpu::GPUModuleOp>(mod.getLoc(), kModuleName);

    for (func::FuncOp f : marked) {
      // gpu.module carries a gpu.module_end terminator; insert before it.
      Block *gbody = gmod.getBody();
      OpBuilder gb = gbody->mightHaveTerminator()
                         ? OpBuilder::atBlockTerminator(gbody)
                         : OpBuilder::atBlockEnd(gbody);
      auto gfunc = gb.create<gpu::GPUFuncOp>(f.getLoc(), f.getName(),
                                             f.getFunctionType());
      gfunc->setAttr(gpu::GPUDialect::getKernelFuncAttrName(), gb.getUnitAttr());
      // The lowering drops function attributes; a {mir.noalias} promise survives
      // on the gpu.module, for --mir-noalias-descriptors.
      if (f->hasAttr("mir.noalias")) {
        SmallVector<Attribute> names;
        if (auto old = gmod->getAttrOfType<ArrayAttr>(mir::kMirNoaliasKernelsAttr))
          names.append(old.begin(), old.end());
        names.push_back(gb.getStringAttr(f.getName()));
        gmod->setAttr(mir::kMirNoaliasKernelsAttr, gb.getArrayAttr(names));
      }
      // Collect the block's shared buffers before moving the body. The argument
      // attributes belong to the original function.
      SmallVector<unsigned> wg;
      for (unsigned i = 0; i < f.getNumArguments(); ++i)
        if (f.getArgAttr(i, kWorkgroupAttr))
          wg.push_back(i);
      // The Galerkin launcher can opt into more shared memory. Keep the original
      // static ABI whenever the packed block fits, including kernels with no launch record.
      constexpr unsigned kAlign = 16;
      SmallVector<int64_t> offsets;
      int64_t dynamicBytes = 0;
      const auto target = mir::getGpuTarget(f);
      if (f->hasAttr("mir.allow_dynamic_shared") && !target.isAmd()) {
        for (unsigned i : wg) {
          auto t = cast<MemRefType>(f.getArgument(i).getType());
          if (!t.hasStaticShape() || !t.getLayout().isIdentity() ||
              !t.getElementType().isIntOrFloat() || t.getElementTypeBitWidth() % 8) {
            f.emitOpError("expected packed, byte-addressable workgroup scratch");
            return signalPassFailure();
          }
          dynamicBytes = llvm::alignTo(dynamicBytes, kAlign);
          offsets.push_back(dynamicBytes);
          dynamicBytes += t.getNumElements() * (t.getElementTypeBitWidth() / 8);
        }
        if (dynamicBytes <= target.maxSharedBytes)
          dynamicBytes = 0;
      }
      // Only dynamic kernels append a third word to {threads, elements}.
      auto threads = f->getAttrOfType<IntegerAttr>("mir.block_threads");
      if (threads || dynamicBytes) {
        auto perBlock = f->getAttrOfType<IntegerAttr>("mir.elements_per_block");
        SmallVector<int64_t> record{threads ? threads.getInt() : target.waveSize,
                                    perBlock ? perBlock.getInt() : 1};
        if (dynamicBytes)
          record.push_back(dynamicBytes);
        int64_t count = record.size();
        auto type = MemRefType::get({count}, gb.getI64Type());
        auto values = DenseElementsAttr::get(RankedTensorType::get({count}, gb.getI64Type()),
                                             ArrayRef<int64_t>(record));
        gb.create<memref::GlobalOp>(f.getLoc(), gb.getStringAttr((f.getName() + "__launch").str()),
                                    /*sym_visibility=*/StringAttr(), TypeAttr::get(type), values, gb.getUnitAttr(),
                                    IntegerAttr());
      }
      // Argument attributes carry over to the kernel.
      for (unsigned i = 0; i < f.getNumArguments(); ++i)
        if (DictionaryAttr attrs = f.getArgAttrDict(i))
          gfunc.setArgAttrs(i, attrs);
      // takeBody replaces the entry block the builder just made, so the argument
      // values the body already refers to come across unchanged.
      gfunc.getBody().takeBody(f.getBody());
      // Constant tables the body reads (memref.get_global) resolve in the nearest
      // symbol table, which is now the gpu.module: they move along.
      gfunc.walk([&](memref::GetGlobalOp get) {
        if (gmod.lookupSymbol(get.getName()))
          return;
        if (auto global = mod.lookupSymbol<memref::GlobalOp>(get.getName()))
          gb.clone(*global.getOperation());
        // How the launcher fills a folded table (--mir-even-odd): read by the host only.
        if (auto record = mod.lookupSymbol<memref::GlobalOp>((get.getName() + "__fold").str()))
          if (!gmod.lookupSymbol(record.getSymName())) gb.clone(*record.getOperation());
      });
      // A kernel ends in gpu.return, and only a void one can: a result would
      // have to come back through an out-parameter.
      gfunc.walk([&](func::ReturnOp r) {
        OpBuilder rb(r);
        rb.create<gpu::ReturnOp>(r.getLoc(), r.getOperands());
        r.erase();
      });
      // The numeric shared-memory space (3 on NVVM, and LDS on AMDGPU), not
      // #gpu.address_space<workgroup>: the separate vector/memref-to-LLVM passes
      // of the lowering have no mapping for the attribute (only
      // --convert-gpu-to-nvvm does), and would leave every transfer on shared
      // memory unconverted.
      auto space = b.getI64IntegerAttr(3);
      OpBuilder scratch = OpBuilder::atBlockBegin(&gfunc.getBody().front());
      Value arena;
      if (dynamicBytes) {
        // An external zero-length array lowers to PTX .extern .shared ... [].
        // LLVM 19 lowers gpu.dynamic_shared_memory with internal linkage instead.
        auto bytes = MemRefType::get({0}, gb.getI8Type(), MemRefLayoutAttrInterface(), space);
        auto name = gb.getStringAttr((f.getName() + "__scratch").str());
        gb.create<memref::GlobalOp>(f.getLoc(), name, StringAttr(), TypeAttr::get(bytes),
                                    Attribute(), UnitAttr(), gb.getI64IntegerAttr(kAlign));
        arena = scratch.create<memref::GetGlobalOp>(f.getLoc(), bytes, name.getValue());
      }
      for (auto [j, i] : llvm::enumerate(wg)) {
        auto t = cast<MemRefType>(gfunc.getArgument(i).getType());
        auto mem = MemRefType::get(t.getShape(), t.getElementType(), t.getLayout(), space);
        Value storage;
        if (arena) {
          auto shift = scratch.create<arith::ConstantIndexOp>(f.getLoc(), offsets[j]);
          storage = scratch.create<memref::ViewOp>(f.getLoc(), mem, arena, shift, ValueRange{});
        } else {
          storage = gfunc.addWorkgroupAttribution(mem, gfunc.getLoc());
        }
        gfunc.getArgument(i).replaceAllUsesWith(storage);
      }
      for (unsigned i : llvm::reverse(wg))
        gfunc.eraseArgument(i);
      // The host's arrays are global memory: say so (address space 1), so AMDGPU reads them
      // with global_load instead of flat_load without having to infer it. NVPTX treats kernel
      // pointer arguments as global by itself, and the committed PTX keeps the default space.
      if (mir::getGpuTarget(gfunc).isAmd()) {
        auto global = b.getI64IntegerAttr(1);
        // Only the declared inputs: the workgroup attributions follow them as block arguments.
        SmallVector<Type> inputs;
        for (unsigned i = 0, n = gfunc.getFunctionType().getNumInputs(); i < n; ++i) {
          BlockArgument a = gfunc.getArgument(i);
          if (auto t = dyn_cast<MemRefType>(a.getType()); t && !t.getMemorySpace())
            a.setType(MemRefType::get(t.getShape(), t.getElementType(), t.getLayout(), global));
          inputs.push_back(a.getType());
        }
        gfunc.setFunctionType(b.getFunctionType(inputs, {}));
      }
      mir::refreshViewTypes(gfunc);

      // The kernel ABI: every memref argument comes from a device allocator
      // (cudaMalloc / hipMalloc: at least 256-byte aligned), and every
      // workgroup buffer is placed 16-byte aligned. Stated, LLVM merges a lane's
      // two f64 fragment entries into one 16-byte access; unstated, NVPTX splits
      // every such access in two. A workgroup buffer left at its default
      // .align 8 while read 16 bytes at a time would be aligned only by luck.
      for (unsigned j = 0; j < gfunc.getNumWorkgroupAttributions(); ++j)
        gfunc.setWorkgroupAttributionAttr(j, "llvm.align",
                                          b.getI64IntegerAttr(kAlign));
      OpBuilder eb = OpBuilder::atBlockBegin(&gfunc.getBody().front());
      for (unsigned i = 0; i < gfunc.getNumArguments(); ++i)
        if (isa<MemRefType>(gfunc.getArgument(i).getType()))
          eb.create<memref::AssumeAlignmentOp>(gfunc.getLoc(),
                                               gfunc.getArgument(i), kAlign);
      if (maxnreg > 0)
        gfunc->setAttr("nvvm.maxnreg", b.getI32IntegerAttr(maxnreg));
      f.erase();
    }
  }
};

}  // namespace

namespace mir {
void registerGpuWrapPass() { PassRegistration<GpuWrapPass>(); }
}  // namespace mir
