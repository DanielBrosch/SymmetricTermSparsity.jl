module SDPAssemblyTests
using Test, LinearAlgebra, SparseArrays
using FlagSOS, JuMP
import SymmetricTermSparsity

# The assembly functions are internal to the FlagSOS extension.
const Assembly = Base.get_extension(SymmetricTermSparsity, :SymmetricTermSparsityFlagSOSExt)
const specht_key = Assembly.specht_key
const gram_model = Assembly.gram_model
const prune_sdp_blocks! = Assembly.prune_sdp_blocks!
const compute_sdp! = Assembly.compute_sdp!
const build_sdp_model = Assembly.build_sdp_model

function assembly_fixture(N)
    m = FlagModel{SymmetricFunction,N,Float64}()
    flags = SymmetricFunction.([Int[], [1], [2], [1, 1]])
    for fs in (flags, reverse(flags), flags[1:2])
        lm = addLasserreBlock!(m)
        addFlag!.(Ref(lm), fs)
    end
    m.objective = 1.0 * SymmetricFunction([2])
    # The extension supports N = :limit only without localizing blocks.
    N === :limit && return m
    for constant in (2.0, 2.0, 3.0)
        g = constant * one(SymmetricFunction) - 1.0 * SymmetricFunction([2])
        sm = addInequality_Lasserre!(m, g, 0)
        addFlag!.(Ref(sm.baseModel), flags)
    end
    for k in (1, 2), reverse_basis in (false, true)
        g = 1.0 * PartiallyLabeledFlag(SymmetricFunction(zeros(Int, k)); n=k)
        sm = addInequality_Lasserre!(m, g, 0)
        fs = [PartiallyLabeledFlag(SymmetricFunction(v); n=k)
              for v in (zeros(Int, k), [1; zeros(Int, k - 1)], [zeros(Int, k); 1])]
        addFlag!.(Ref(sm.baseModel), reverse_basis ? reverse(fs) : fs)
    end
    if N == 6
        sm = addInequality_Lasserre!(m, 2.0 * one(SymmetricFunction), 0)
        addFlag!.(Ref(sm.baseModel), flags)
        sm.reservedVerts = 1
    end
    return m
end

function check_sdp_data(a, b)
    @test modelSize(a) == modelSize(b)
    for (sa, sb) in zip(a.subModels, b.subModels)
        for flag in union(keys(sa.sdpData), keys(sb.sdpData))
            for (mu, basis) in gram_model(sa).basis
                zero_matrix = spzeros(length(basis), length(basis))
                A = get(get(sa.sdpData, flag, Dict()), mu, zero_matrix)
                B = get(get(sb.sdpData, flag, Dict()), mu, zero_matrix)
                @test isapprox(A, B; atol=1e-12, rtol=1e-12)
            end
        end
    end
end

# Variable indices identify corresponding Gram entries across the two models.
affine_coefficients(e) = Dict(index(v).value => c for (c, v) in linear_terms(e) if !iszero(c))
maximized(model) = (objective_sense(model) == MAX_SENSE ? 1.0 : -1.0) * objective_function(model)
function check_jump_models(a, b)
    @test num_variables(a.model) == num_variables(b.model)
    @test num_constraints(a.model; count_variable_in_set_constraints=true) ==
          num_constraints(b.model; count_variable_in_set_constraints=true)
    @test keys(a.variables) == keys(b.variables)
    for flag in keys(a.variables)
        @test affine_coefficients(a.variables[flag]) == affine_coefficients(b.variables[flag])
        ca, cb = constraint_object(a.constraints[end][flag]), constraint_object(b.constraints[end][flag])
        @test affine_coefficients(ca.func) == affine_coefficients(cb.func)
        @test ca.set == cb.set
    end
    @test index(a.t) == index(b.t)
    # FlagSOS minimizes -t and the extension maximizes t.
    @test affine_coefficients(maximized(a.model)) == affine_coefficients(maximized(b.model))
end

@testset "SDP assembly" begin
    # Suppress FlagSOS's progress output, but let test failures reach the runner.
    pushdisplay(TextDisplay(devnull))
    try
        for N in (3, 6, :limit)
            @testset "N = $N" begin
                original = redirect_stdout(devnull) do
                    m = assembly_fixture(N)
                    computeSDP!(m)
                    m
                end
                assembled = deepcopy(original)
                compute_sdp!(assembled)
                check_sdp_data(original, assembled)
                # Rebuilding must not accumulate old matrix entries.
                compute_sdp!(assembled)
                check_sdp_data(original, assembled)
                old_jm = redirect_stdout(() -> buildJuMPModel(original), devnull)
                check_jump_models(old_jm, build_sdp_model(original))

                pruned = prune_sdp_blocks!(deepcopy(original))
                @test length(modelSize(pruned)) < length(modelSize(original))
                compute_sdp!(pruned)
                # Every removed block must embed, coefficient by coefficient,
                # into a surviving block with the same multiplier.
                multiplier(sm) = sm isa FlagSOS.LasserreModel ? nothing :
                    (sm.inequality.coeff, sm.reservedVerts)
                for sm in original.subModels, (mu, basis) in gram_model(sm).basis
                    candidates = filter(pruned.subModels) do candidate
                        lm = gram_model(candidate)
                        typeof(lm) == typeof(gram_model(sm)) &&
                            multiplier(candidate) == multiplier(sm) && haskey(lm.basis, mu) &&
                            issubset(Set(specht_key.(basis)), Set(specht_key.(lm.basis[mu])))
                    end
                    @test !isempty(candidates)
                    isempty(candidates) && continue
                    kept = first(candidates)
                    keys_kept = specht_key.(gram_model(kept).basis[mu])
                    indices = [findfirst(==(specht_key(sp)), keys_kept) for sp in basis]
                    for flag in union(keys(sm.sdpData), keys(kept.sdpData))
                        A = get(get(sm.sdpData, flag, Dict()), mu, spzeros(length(basis), length(basis)))
                        B = get(get(kept.sdpData, flag, Dict()), mu, spzeros(length(keys_kept), length(keys_kept)))
                        @test isapprox(Symmetric(A, :U), Symmetric(B, :U)[indices, indices];
                                       atol=1e-12, rtol=1e-12)
                    end
                end
            end
        end
    finally
        popdisplay()
    end
end
end
