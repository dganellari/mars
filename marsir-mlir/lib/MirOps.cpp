#include "mir/MirOps.h"

#include "mir/MirDialect.h"
#include "mlir/IR/Builders.h"
#include "mlir/IR/OpImplementation.h"

using namespace mir;

// Generated op definitions.
#define GET_OP_CLASSES
#include "mir/MirOps.cpp.inc"

// Zero-operand terminator builder for mir.flux's implicit terminator.
void mir::YieldOp::build(mlir::OpBuilder &, mlir::OperationState &) {}

// unbind(bind(x)) -> x when the round-trip returns the same tensor type.
mlir::OpFoldResult mir::UnbindOp::fold(FoldAdaptor) {
  if (auto bind = getBlock().getDefiningOp<mir::BindOp>())
    if (bind.getData().getType() == getType())
      return bind.getData();
  return {};
}

static bool entityWords(mlir::Value value) {
  auto type = llvm::dyn_cast<mlir::MemRefType>(value.getType());
  return type && type.getRank() == 1 && type.getElementType().isInteger(32);
}

mlir::LogicalResult mir::DssOp::verify() {
  const bool epilogue = !getEpilogue().empty();
  unsigned hexTables = 0;
  for (mlir::Value v : {getFaceNbr(), getFaceCode(), getEdgeOf(), getEdgeOff(),
                        getEdgeEnt(), getVertOf(), getVertOff(), getVertEnt()})
    hexTables += static_cast<bool>(v);
  if (getTetStars().empty()) {
    if (hexTables != 8)
      return emitOpError("requires complete hex topology or tet_stars(row, offsets, entries)");
  } else {
    if (hexTables || getTetStars().size() != 3)
      return emitOpError("tet_stars needs three tables and excludes hex topology");
    if (epilogue || !getFlags().empty())
      return emitOpError("tet_stars supports nodal sums without an epilogue or flags");
    auto real = getValues().getType().getElementType();
    if (getGhost().getType().getElementType() != real ||
        (getMinus() && getMinus().getType().getElementType() != real) ||
        (getOuts().size() == 1 && mlir::cast<mlir::MemRefType>(getOuts()[0].getType()).getElementType() != real))
      return emitOpError("local, ghost, minus and output scalar types must match");
  }
  const int64_t r = getReductions();
  if (r < 0)
    return emitOpError("reductions must be >= 0");
  if (!getFlags().empty() && getFlags().size() != 2 && getFlags().size() != 3)
    return emitOpError("expected counting and packed Dirichlet bits, or counting and edge/vertex flags");
  if (getFlags().size() == 2 && (!entityWords(getFlags()[0]) || !entityWords(getFlags()[1])))
    return emitOpError("packed flags need two rank-one i32 memrefs");
  if (!epilogue) {
    if (getOuts().size() != 1 || r != 0 || !getCopies().empty() || getPartials())
      return emitOpError("without an epilogue: one outs array, no copies, reductions or partials");
    return mlir::success();
  }
  if (getFlags().empty())
    return emitOpError("an epilogue needs counting and Dirichlet flags");
  if ((r > 0) != (getPartials() != nullptr))
    return emitOpError("partials are needed exactly when reductions > 0");
  mlir::Block &body = getEpilogue().front();
  if (body.getNumArguments() != 3 + getCopies().size())
    return emitOpError("the epilogue takes (sum, dirichlet, counted) and one value per copies array");
  auto yield = llvm::dyn_cast<mir::YieldOp>(body.getTerminator());
  if (!yield || yield.getNumOperands() != getOuts().size() + r)
    return emitOpError("the epilogue yields one value per outs array, then the reduction terms");
  return mlir::success();
}

mlir::LogicalResult mir::FluxOp::verify() {
  if (getResults().empty())
    return emitOpError("needs a result");
  auto grid = llvm::dyn_cast<mlir::RankedTensorType>(getResult(0).getType());
  if (!grid)
    return emitOpError("results must be ranked tensors");
  if (!getDims())
    return mlir::success();
  if (getDims()->size() != getInputs().size())
    return emitOpError("dims needs one entry per input");
  for (auto [input, attr] : llvm::zip(getInputs(), *getDims())) {
    auto dims = llvm::dyn_cast<mlir::DenseI64ArrayAttr>(attr);
    auto type = llvm::dyn_cast<mlir::RankedTensorType>(input.getType());
    if (!dims || !type || type.getRank() != (int64_t)dims.size())
      return emitOpError("each dims entry is an i64 array as long as its input's rank");
    int64_t last = -1;
    for (auto [k, d] : llvm::enumerate(dims.asArrayRef())) {
      if (d <= last || d >= grid.getRank())
        return emitOpError("dims must be increasing grid dimensions");
      if (type.getDimSize(k) != grid.getDimSize(d))
        return emitOpError("an input's extent must match the grid along its dimension");
      last = d;
    }
  }
  return mlir::success();
}

// Node numbers of a block stay well inside 32 bits up to these sizes.
static mlir::LogicalResult verifyBlock(mlir::Operation *op, int64_t degree, int64_t block) {
  if (degree < 1 || degree > 8 || block < 1 || block > 64)
    return op->emitOpError("degree must be in [1, 8] and block in [1, 64]");
  return mlir::success();
}

mlir::LogicalResult mir::BlockSumOp::verify() { return verifyBlock(*this, getDegree(), getBlock()); }

mlir::LogicalResult mir::BlockSkeletonOp::verify() { return verifyBlock(*this, getDegree(), getBlock()); }

mlir::LogicalResult mir::InterpolateOp::verify() {
  if (getCounting() && getAccumulate())
    return emitOpError("counting writes zeros on the other copies, so it cannot accumulate");
  return mlir::success();
}

mlir::LogicalResult mir::CellwiseOp::verify() {
  const int64_t r = getReductions();
  if (r < 0)
    return emitOpError("reductions must be >= 0");
  if ((r > 0) != (getPartials() != nullptr))
    return emitOpError("partials are needed exactly when reductions > 0");
  if (getDirichlet().size() == 1 && !entityWords(getDirichlet()[0]))
    return emitOpError("packed Dirichlet flags need a rank-one i32 memref");
  if (!getDirichlet().empty() && getDirichlet().size() != 1 && getDirichlet().size() != 5)
    return emitOpError("dirichlet takes (face_code, edge_of, vert_of, edge_dirichlet, vert_dirichlet)");
  const unsigned flags = getDirichlet().empty() ? 1 : 2;
  mlir::Block &body = getBody().front();
  if (body.getNumArguments() != flags + getInputs().size())
    return emitOpError("the body takes (counted[, dirichlet]) and one value per inputs array");
  auto yield = llvm::dyn_cast<mir::YieldOp>(body.getTerminator());
  if (!yield || yield.getNumOperands() != getOuts().size() + r)
    return emitOpError("the body yields one value per outs array, then the reduction terms");
  return mlir::success();
}
