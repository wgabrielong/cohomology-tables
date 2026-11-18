#=
Reduced powers P^k (odd p), and the same evaluation at p = 2 (Sq^k), from the
May–Steenrod chains of maysteenrod.jl.

Design (contract, Amendment 1, which supersedes the plan's table-reading design):
the chain-level operation is built natively by maysteenrod.jl (the
Kaufmann–Medina-Mardones May–Steenrod construction) and evaluated here. No
precomputed table is read at run time. The ComCH reference tables in
data/steenrod_chains/p{p}_k{k}_n{n}.json are a test-only cross-check of
maysteenrod.jl's chains; this file never loads them.

Evaluation (plan and contract): for a degree-n cochain α and an N-face
σ = [v_0 < ... < v_N] of K, N = n + 2k(p−1) (odd p) or n + k (p = 2),

    (P^k α)(σ) = ε · Σ_t c_t · α(σ|F_1) · ... · α(σ|F_p),   σ|F = (v_i)_{i ∈ F},

where (c_t, F_1..F_p) are the terms of `steenrod_chain(p, k, n)`. Every factor
has n + 1 vertices by construction (the homogeneous filter), so a factor of
another length cannot occur; the evaluator checks it before any `face_index`
lookup (which throws on a face of the wrong length) and throws if it is broken,
rather than skip the factor. σ|F is a subset of a face, hence a face of K.

The sign ε. Pairing α^{⊗p} with the chain either carries the Koszul sign of
moving p degree-n cochains past p degree-n chains, ε = (−1)^(n·p(p−1)/2), or
no sign, ε = 1. The two differ only for odd n at p ≡ 3 (mod 4) (at p = 3,
ε = (−1)^n), and the catalogue never applies P^k to an odd-degree class, so
the choice is fixed by the suspension tests (plan, Stage 4; test_powers.jl;
σz(τ ∪ {a}) = z(τ) on ΣK = K ∪ K*a ∪ K*b). They decide for the Koszul sign:
[P^1 σy] = σ[P^1 y] in H^7(ΣCP^3; F_3) for every y ∈ H^2(CP^3; F_3), and
[P^1 σu] = σ[P^1 u] in H^9(ΣHP^2; F_3) for every u ∈ H^4(HP^2; F_3), hold
with ε = (−1)^n (even exactly, on cochains) and fail with ε = 1 (which gives
P^1(σz) = −σ(P^1 z) exactly, on cochains). The reason is visible in the
chains: at p = 3, the terms of T_{n+1} whose factors all end at the last
vertex N_{n+1}, that vertex dropped, are −T_n (n = 2, 3, 4 for k = 1, and
n = 0..4 for k = 0), so P(σz) = −ε_{n+1}ε_n σ(Pz) on cochains, and only an ε
that alternates with n makes P commute with σ. Independently, P^0 = id on
cochains of every degree with the Koszul sign, but P^0 = −id in odd degrees
without it (the chain of P^0 at p = 3 is (−1)^n ((0..n), (0..n), (0..n))).
Hence `KOSZUL_DEFAULT = true`. The switch stays, so the tests can show the
other choice failing.

Build on: maysteenrod.jl (the chains); `faces`, `face_index`, `is_cocycle`
(complex.jl); `SparseVec` (linalg.jl); `coords` on a `StoredCohomology`
(basis.jl), never mutating it, after `_require_basis` and `_require_cocycles`
(basis.jl) on the source and target degrees, so that a `StoredCohomology` built
by hand fails closed as the Bockstein's does.
=#

"""
    KOSZUL_DEFAULT

The default of the `koszul` keyword of [`power_cochain`](@ref),
[`power`](@ref) and [`power_matrix`](@ref): `true`, i.e. the pairing of
`α^{⊗p}` with the May–Steenrod chain carries the Koszul sign
`ε = (−1)^(n·p(p−1)/2)`. Decided by the suspension tests (see the header of
powers.jl): with it, `[P^1 σz] = σ[P^1 z]` on ΣCP^3 (`σz` of degree 3) and
ΣHP^2 (degree 5) at p = 3, and `P^0 = id`; with `ε = 1` both suspension tests
fail and `P^0 = −id` in odd degrees.
"""
const KOSZUL_DEFAULT = true

# ε = (−1)^(n·p(p−1)/2) with the Koszul sign, else 1.
_pow_sign(n::Int, p::Int, koszul::Bool) = koszul && isodd(n) && isodd(p * (p - 1) ÷ 2) ? -1 : 1

# The terms of `chain` in the evaluator's form: the distinct factors `sel` (each
# a list of positions in [0..N]), the coefficients, and for term t and factor j
# the position `fac[j, t]` of its factor in `sel`. Checks every factor's length
# (n + 1) and shape before anything is looked up.
function _pow_compile(chain::SteenrodChain)
  p, n, N = chain.p, chain.n, chain.N
  ids, sel = Dict{Vector{Int},Int}(), Vector{Int}[]
  T = length(chain.terms)
  coef, fac = Vector{Int}(undef, T), Matrix{Int}(undef, p, T)
  for (t, (c, Fs)) in enumerate(chain.terms)
    1 <= c <= p - 1 || error("internal error: chain term $t has coefficient $c")
    length(Fs) == p || error("internal error: chain term $t has $(length(Fs)) factors, not $p")
    coef[t] = c
    for (j, F) in enumerate(Fs)
      length(F) == n + 1 ||
        error("internal error: chain term $t has a factor of $(length(F)) vertices, not n + 1 = $(n + 1)")
      first(F) >= 0 && last(F) <= N && all(i -> F[i] < F[i + 1], 1:n) ||
        error("internal error: chain term $t has a factor $F that is not a face of [0..$N]")
      fac[j, t] = get!(ids, F) do
        push!(sel, F)
        length(sel)
      end
    end
  end
  return sel, coef, fac
end

# P^k (Sq^k at p = 2) of the degree-n cochains αs on K, all at once: one pass
# over the N-faces, looking up each distinct factor σ|F once per face.
function _pow_cochains(K::SimplicialComplex, n::Int, k::Int, αs::AbstractVector{SparseVec},
                       p::Int, koszul::Bool)
  N, _ = _may_degrees(p, k, n)
  b, nf = length(αs), n_faces(K, n)
  αs = map(enumerate(αs)) do (j, α)
    α = _as_residues(α, p)
    isempty(α.idx) || α.idx[end] <= nf ||
      throw(ArgumentError("cochain $j has index $(α.idx[end]) > f_$n = $nf"))
    α
  end
  zero_out() = [SparseVec() for _ in 1:b]
  (N > dimension(K) || all(iszero, αs)) && return zero_out()
  A = zeros(Int, nf, b)                 # A[face, j] = α_j(face), residues
  for (j, α) in enumerate(αs)
    A[α.idx, j] = α.val
  end
  sel, coef, fac = _pow_compile(_may_shared_chain(p, k, n))
  ε = _pow_sign(n, p, koszul)
  T, S = length(coef), length(sel)
  fidx = zeros(Int, S)
  key = Vector{Int}(undef, n + 1)
  oi, ov = [Int[] for _ in 1:b], [Int[] for _ in 1:b]
  for (s, σ) in enumerate(faces(K, N))
    for f in 1:S
      F = sel[f]
      for q in 1:(n + 1)
        key[q] = σ[F[q] + 1]
      end
      i = face_index(K, n, key)
      i == 0 && error("internal error: $key, a subset of the face $σ, is not a face of K")
      fidx[f] = i
    end
    for j in 1:b
      acc = 0
      for t in 1:T
        x = coef[t]
        for q in 1:p
          v = A[fidx[fac[q, t]], j]
          if v == 0
            x = 0
            break
          end
          x = mod(x * v, p)
        end
        acc += x
      end
      r = mod(ε * acc, p)
      r == 0 || (push!(oi[j], s); push!(ov[j], r))
    end
  end
  return [SparseVec(oi[j], ov[j]) for j in 1:b]
end

"""
    power_cochain(K, n, k, α, p; koszul = KOSZUL_DEFAULT) -> SparseVec

The cochain-level `P^k α` (odd p) or `Sq^k α` (p = 2) of the degree-`n`
cochain `α` on `K`, a cochain of degree `N = n + 2k(p − 1)` (odd p) or `n + k`
(p = 2): `(Op α)(σ) = ε Σ_t c_t ∏_j α(σ|F_j)` over the `N`-faces
`σ = [v_0 < ... < v_N]` of `K`, `σ|F = (v_i)_{i ∈ F}`, with the terms
`(c_t, F_1..F_p)` of [`steenrod_chain`](@ref)`(p, k, n)` and
`ε = (−1)^(n·p(p−1)/2)` when `koszul` (see [`KOSZUL_DEFAULT`](@ref)), else 1.

Zero (and no chain is built) when `N > dim K` or `α = 0`. `α` need not be a
cocycle; a non-canonical `α` is canonicalised mod p first. Throws an
`ArgumentError` for a `p` above [`MAX_PRIME`](@ref) (refused before primality
is tested) or not prime, a negative `k` or `n`, an unstable
`(k, n)` (`k > n` at p = 2, `2k > n` at odd p: zero by instability, never
evaluated), an `N` that does not fit in an `Int`, or an index of `α` beyond the
`n`-faces of `K`; and, when the chain has to be built (`N ≤ dim K`, `α ≠ 0`),
wherever [`steenrod_chain`](@ref) refuses to build it: a `p` above
`FpKernel._MAY_MAX_PRIME` = 7 (only `P^0` is left there), and beyond its
work bounds (`FpKernel._MAY_MAX_SURJECTIONS` surjections in ψ,
`FpKernel._MAY_MAX_WORK` (surjection, cut) pairs), which refuse some stable
requests with `N` far below 15 (`P^0` at p = 7 on degree 2).
"""
function power_cochain(K::SimplicialComplex, n::Integer, k::Integer, α::SparseVec, p::Integer;
                       koszul::Bool = KOSZUL_DEFAULT)
  _may_degrees(p, k, n)
  return only(_pow_cochains(K, Int(n), Int(k), [α], Int(p), koszul))
end

# The columns `cols` of P^k: H^n → H^N in S's stored basis. The callers have
# checked that the stored classes of degrees n and N are bases and that both
# groups are non-zero; the target representatives, which `coords` reduces
# against, must also be cocycles (basis.jl), checked here, after the fast paths.
function _pow_columns(S::StoredCohomology, k::Int, n::Int, cols::AbstractVector{Int}, koszul::Bool)
  K, p = S.K, S.p
  N, _ = _may_degrees(p, k, n)
  _require_cocycles(S, N)
  αs = SparseVec[S.reps[n + 1][j] for j in cols]
  for (j, α) in zip(cols, αs)
    is_cocycle(K, n, α, p) ||
      throw(ArgumentError("the stored degree-$n representative $j is not a cocycle over F_$p"))
  end
  zs = _pow_cochains(K, n, k, αs, p, koszul)
  M = zeros(Int, n_classes(S, N), length(cols))
  for (c, (j, z)) in enumerate(zip(cols, zs))
    is_cocycle(K, N, z, p) ||
      error("internal error: the degree-$N image of the cocycle representative $j of degree $n " *
            "is not a cocycle")
    M[:, c] = coords(S, N, z)
  end
  return M
end

"""
    power_matrix(S::StoredCohomology, k, n; koszul = KOSZUL_DEFAULT) -> Matrix{Int}

The matrix of `P^k : H^n → H^{n + 2k(p−1)}` (odd p) or `Sq^k : H^n → H^{n+k}`
(p = 2), `p = S.p`, in the stored basis of `S`: size
`(n_classes(S, N), n_classes(S, n))`, column `j` the coordinates of the image of
the `j`-th stored degree-`n` class, entries residues in `0:p-1`. No chain or
cochain is built when either group is 0 (in particular when `N > dim`: then the
matrix has 0 rows).

Throws an `ArgumentError` for an unstable `(k, n)` (`k > n` at p = 2, `2k > n`
at odd p: zero by instability, to be recorded as such, not computed), a negative
`k` or `n`, an `N` that does not fit in an `Int`, stored classes of degree `n` or
`N` that are not a basis (independent modulo the coboundaries, `dim H^d` of
them; checked before the fast path, as [`bockstein_matrix`](@ref) does), a
stored representative of degree `n` or (when both groups are non-zero) `N` that
is not a cocycle, or a chain that [`steenrod_chain`](@ref) refuses to build
(when both groups are non-zero), in particular at a `p` above
`FpKernel._MAY_MAX_PRIME` = 7 (only `P^0` is left there) and beyond its work bounds
(`FpKernel._MAY_MAX_SURJECTIONS` surjections in ψ, `FpKernel._MAY_MAX_WORK`
(surjection, cut) pairs; they refuse some stable requests with `N` far below
15, such as `P^0` at p = 7 on degree 2); and an `ErrorException` if an image is
not a cocycle (a broken invariant).
"""
function power_matrix(S::StoredCohomology, k::Integer, n::Integer; koszul::Bool = KOSZUL_DEFAULT)
  N, _ = _may_degrees(S.p, k, n)
  _require_basis(S, Int(n))
  _require_basis(S, N)
  rows, cols = n_classes(S, N), n_classes(S, n)
  (rows == 0 || cols == 0) && return zeros(Int, rows, cols)
  return _pow_columns(S, Int(k), Int(n), 1:cols, koszul)
end

"""
    power(S::StoredCohomology, k, (n, i); koszul = KOSZUL_DEFAULT) -> Vector{Int}

`P^k` (odd p) or `Sq^k` (p = 2) of the `i`-th stored degree-`n` class, in the
stored basis of `H^N`: column `i` of [`power_matrix`](@ref)`(S, k, n)`. Empty
when `H^N = 0` (in particular above the dimension). Throws as `power_matrix`,
the bounds of [`steenrod_chain`](@ref) included (a `p` above
`FpKernel._MAY_MAX_PRIME` = 7; `FpKernel._MAY_MAX_SURJECTIONS`
surjections in ψ, `FpKernel._MAY_MAX_WORK` (surjection, cut) pairs, which refuse
some stable requests with `N` far below 15), and for a class `i` that does not
exist.
"""
function power(S::StoredCohomology, k::Integer, x::Tuple{Integer,Integer}; koszul::Bool = KOSZUL_DEFAULT)
  n, i = x
  N, _ = _may_degrees(S.p, k, n)
  1 <= i <= n_classes(S, n) || throw(ArgumentError("no class $i in degree $n"))
  _require_basis(S, Int(n))
  _require_basis(S, N)
  n_classes(S, N) == 0 && return Int[]
  return vec(_pow_columns(S, Int(k), Int(n), [Int(i)], koszul))
end
