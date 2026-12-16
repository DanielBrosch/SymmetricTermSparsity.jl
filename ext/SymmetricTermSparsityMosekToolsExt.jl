module SymmetricTermSparsityMosekToolsExt

using MosekTools: MosekTools

# `solve_relaxation` uses this optimizer when none is given.
const Optimizer = MosekTools.Optimizer

end
