#=
The May–Steenrod chains, built natively.

Design (contract, Amendment 1, which supersedes the plan's ComCH-table design):
every computation is done by this package, and ComCH is not a computational
dependency. This file constructs the chain-level reduced powers (and, at p = 2,
the squares) itself, following the Kaufmann–Medina-Mardones May–Steenrod map
(R. M. Kaufmann and A. M. Medina-Mardones, "Cochain level May–Steenrod
operations", Forum Math. 33 (2021) 1507–1526) as ComCH implements it. For a
prime p, an index k ≥ 0 and a cochain degree n ≥ 0, in ComCH's homological
grading q = −n, s = −k:

  1. The May–Steenrod map ψ from the minimal free resolution W of Z over the
     cyclic group C_p to the surjection operad, at the basis element e_d:
         ψ(e_0) = (1, 2, ..., p),    ψ(e_d) = h(op_d · ψ(e_{d−1})),
     op_d = T = ρ − 1 for odd d and N = 1 + ρ + ... + ρ^{p−1} for even d,
     ρ = (2, 3, ..., p, 1), acting on a surjection by relabelling its values,
     with the McClure–Smith sign; h = s + Σ_{t=1}^{p−2} i^t s p^t is the
     contracting homotopy (s prepends 1; i prepends 1 and shifts the other
     values up; p deletes a unique 1 and shifts the others down). The recursion
     runs over Z and is reduced mod p at the end. A key that is not onto
     1..max, or has two equal consecutive values, is zero.
  2. The representative of ComCH's P_s: surjection degree d = s − q = n − k at
     p = 2, and d = (2s − q)(p − 1) = (n − 2k)(p − 1) at odd p (no Bockstein),
     times the normalising coefficient, 1 at p = 2 and
         (−1)^(⌊q/2⌋ + s) · (((p−1)/2)!)^[q odd]
     at odd p, reduced mod p. ⌊q/2⌋ is floor division (`fld`; Julia's `÷`
     truncates and gets every odd n wrong). For p = 3, k = 1 it is +1, −1, −1,
     +1 for n = 2, 3, 4, 5. A negative d is instability (the operation is zero
     on degree-n classes): `steenrod_chain` throws rather than return a chain.
  3. Its action on the top simplex of the standard N-simplex [0..N], with
     N = n + k (p = 2) or N = n + 2k(p − 1) (odd p). A surjection u of length
     L = p + d cuts [0..N] into L consecutive intervals [c_0..c_1],
     [c_1..c_2], ..., [c_{L−1}..c_L], 0 = c_0 ≤ c_1 ≤ ... ≤ c_L = N (the
     iterated Alexander–Whitney diagonal; one-vertex intervals allowed), and
     factor j is the join of the intervals at the positions u^{-1}(j), in
     order. A summand with a degenerate factor (a vertex repeated, where two
     intervals of one fibre meet) is zero. The sign is McClure–Smith's
     (ComCH's `compute_sign`): the Koszul sign of stably sorting the intervals
     by fibre, each weighted by its dimension mod 2, plus, for every two
     consecutive equal values of the sorted surjection, the total weight up to
     and including the first of them. At p = 2 every sign is 1.
  4. The homogeneous filter: only summands whose factors all have the same
     dimension are kept. The factors of one summand have p(n + 1) vertices in
     all (Σ_t (c_t − c_{t−1} + 1) = N + L and N + d = p·n), so these are
     exactly the summands whose every factor has n + 1 vertices: the only ones
     a degree-n cochain sees.

Steps 3 and 4 are done together (`_may_action!`): the cuts are enumerated depth
first, and a branch is abandoned as soon as a factor would repeat a vertex or
exceed n + 1 vertices, so only homogeneous, non-degenerate summands are ever
produced. The coefficient of an output key is the sum, mod p, over the
(surjection, cut) pairs producing it, and the filter depends on the key alone,
so filtering each summand before summing gives exactly what ComCH's filter
after summing gives. `_may_action_unfiltered` is the literal port (every cut,
every summand, nothing filtered); the tests check that filtering its output
gives `_may_action!`'s, on every table and beyond.

The output, a `SteenrodChain`, is a list of terms (c, (F_1, ..., F_p)): c a
residue in 1..p−1 (zero terms dropped), F_j the j-th factor (fibre j of the
surjection, exactly as ComCH builds it), a strictly increasing list of the
n + 1 vertex indices of a face of [0..N]; terms unique, sorted
lexicographically by (F_1, ..., F_p). powers.jl evaluates it on a complex:
(Op α)(σ) = ε Σ_t c_t ∏_j α(σ|F_j), σ|F = (v_i)_{i ∈ F}.

Nothing here reads a file at run time. The ComCH reference tables in
data/steenrod_chains/p{p}_k{k}_n{n}.json (written by scripts/steenrod_chains.py
with ComCH at commit e38bb8a63e75eb6f41381d8a49d614148d117cdb) are a test-only
cross-check: test/test_maysteenrod.jl requires the chains built here to equal
them exactly (the same terms, coefficients, order and `terms_sha256`) for
p = 3, k = 1, n ∈ {2, 3, 4, 5} and for p = 2 up to N = 9, and skips loudly only
if the tables are absent.

Licence. The construction follows ComCH's code closely, function by function
(ComCH, https://github.com/ammedmar/comch, commit
e38bb8a63e75eb6f41381d8a49d614148d117cdb, release 0.2.0):

  _may_psi, _may_h, _may_s, _may_i,    Surjection.may_steenrod_map and its
  _may_p                               inner psi, h, s, i, p
                                       (comch/surjection/surjection.py:790-907)
  _may_act, _may_perm_sign             SurjectionElement.__rmul__ and its
                                       McClure–Smith sign (surjection.py:270-329)
  _may_rotation, _may_norm,            SymmetricRing.rotation_element,
  _may_transposition                   transposition_element, norm_element
                                       (comch/symmetric/symmetric.py:500-593)
  _may_degenerate, _may_clean          SurjectionElement.preferred_rep
                                       (surjection.py:755-783) with
                                       FreeModuleElement.preferred_rep
  _may_boundary                        SurjectionElement.boundary, McClure–Smith
                                       branch (surjection.py:202-268; tests only)
  _may_coefficient,                    Surjection.steenrod_operation_representative
  _may_representative_psq              (surjection.py:923-995)
  _may_sign                            compute_sign in SurjectionElement.__call__
                                       (surjection.py:442-481)
  _may_action_unfiltered,              the simplicial branch of
  _may_action!, _may_cut!,             SurjectionElement.__call__
  _may_factors, _may_emit!             (surjection.py:510-540) on
                                       Simplicial.standard_element, with
                                       SimplicialElement.iterated_diagonal
                                       (comch/simplicial/simplicial.py:429-480)
  _build_steenrod_chain                Steenrod.chain_operations and
                                       _filter_homogeneous
                                       (comch/steenrod/steenrod.py:17-133, 312-318)

so ComCH's licence applies to those parts, alongside this package's own
(GPL-3.0-or-later, see REUSE.toml):

  MIT License

  Copyright (c) 2020 Anibal M. Medina-Mardones

  Permission is hereby granted, free of charge, to any person obtaining a copy
  of this software and associated documentation files (the "Software"), to deal
  in the Software without restriction, including without limitation the rights
  to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
  copies of the Software, and to permit persons to whom the Software is
  furnished to do so, subject to the following conditions:

  The above copyright notice and this permission notice shall be included in all
  copies or substantial portions of the Software.

  THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
  IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
  FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
  AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
  LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
  OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
  SOFTWARE.

Build on: `is_prime` (basis.jl), `sha256_hex` (records.jl), `MAX_FACET_VERTICES`
(complex.jl).
=#

"""
    SteenrodChain

The chain-level representative of `Sq^k` (p = 2) or `P^k` (odd p) on degree-`n`
cochains, as a chain on the standard `N`-simplex `[0..N]`: the value on the top
simplex of Kaufmann–Medina-Mardones' May–Steenrod representative, acting through
the surjection operad with the McClure–Smith signs, homogeneous part, with
ComCH's normalising coefficient included. Built by [`steenrod_chain`](@ref).

* `p`, `k`, `n` -- the prime, the operation index, the cochain degree
* `N`           -- `n + k` (p = 2) or `n + 2k(p − 1)` (odd p): the degree of the image
* `terms`       -- `(c, [F_1, ..., F_p])`: `c` a residue in `1:p-1`; `F_j` the
                   `j`-th factor (fibre `j` of the surjection), a strictly
                   increasing list of the `n + 1` vertex indices of a face of
                   `[0..N]`; unique, sorted lexicographically by `[F_1, ..., F_p]`

Evaluated on a degree-`n` cochain `α` and an `N`-face `σ = [v_0 < ... < v_N]`:
`(Op α)(σ) = ε Σ_t c_t ∏_j α(σ|F_j)`, `σ|F = (v_i)_{i ∈ F}` (see
[`power_cochain`](@ref) for the sign `ε`).
"""
struct SteenrodChain
  p::Int
  k::Int
  n::Int
  N::Int
  terms::Vector{Tuple{Int,Vector{Vector{Int}}}}
end

Base.:(==)(a::SteenrodChain, b::SteenrodChain) =
  a.p == b.p && a.k == b.k && a.n == b.n && a.N == b.N && a.terms == b.terms
Base.hash(c::SteenrodChain, h::UInt) = hash(c.terms, hash((c.p, c.k, c.n, c.N), hash(:SteenrodChain, h)))
Base.show(io::IO, c::SteenrodChain) =
  print(io, "SteenrodChain(p = ", c.p, ", k = ", c.k, ", n = ", c.n, ", N = ", c.N, ", ",
        length(c.terms), length(c.terms) == 1 ? " term)" : " terms)")

"""
    MAX_CHAIN_DIMENSION

The largest image degree `N` [`steenrod_chain`](@ref) builds: 15, the largest
dimension of a complex FpKernel builds (`MAX_FACET_VERTICES − 1`), since a chain
on `[0..N]` is only ever evaluated on `N`-faces. The catalogue needs `N ≤ 8` and
the suspension tests `N = 9`; every `P^k` at p ≥ 5 on a non-zero class needs
`N ≥ 10`, and at p = 11 `N ≥ 22`, which is refused.
"""
const MAX_CHAIN_DIMENSION = MAX_FACET_VERTICES - 1

# Work bounds, so that an absurd request throws instead of running for hours:
# the integral recursion for ψ may hold at most this many surjections, and the
# action may consider at most this many (surjection, cut) pairs (the depth-first
# enumeration visits far fewer: p3_k1_n5, the largest table, is 15 surjections
# times C(17, 8) = 24,310 cuts). Both are named in the Throws lists of
# steenrod_chain and the powers.jl entry points: they refuse some stable
# requests with N far below MAX_CHAIN_DIMENSION (P^0 at p = 7 on degree 2: ψ(e_10)
# in arity 7 has 179,487 surjections), none that the catalogue needs. Neither
# bounds the arity p, which _MAY_MAX_PRIME (below, also in those lists) does.
const _MAY_MAX_SURJECTIONS = 100_000
const _MAY_MAX_WORK = 1_000_000_000

"""
    FpKernel._MAY_MAX_PRIME

The largest prime at which [`steenrod_chain`](@ref) builds a chain: 7, the
largest prime p with 2p ≤ [`MAX_CHAIN_DIMENSION`](@ref). Every `P^k` with
k ≥ 1 lives on N = n + 2k(p − 1) ≥ 2kp ≥ 2p (stability: n ≥ 2k), so above 7 only
`P^0`, the identity, could be built, and a larger arity escapes the other
bounds: the action recurses once per value of a surjection of length p + d, so
`P^0` on degree 0 at p = 50021 overflowed the stack, and one step of ψ multiplies
the surjections by up to p(p − 1) before `_MAY_MAX_SURJECTIONS` is checked, so
`P^0` on degree 1 still ran after 90 s at p = 23, 61, 101 and 1009 (and took
9 s to be refused at p = 11). At p ≤ 7 every stable (k, n) with N ≤ 15 is built
or refused within a second (measured, the slowest 0.7 s: `P^0` at p = 7 on
degree 3).

Only building is refused: [`power_cochain`](@ref) and [`power_matrix`](@ref)
still return zero, building nothing, at any prime up to [`MAX_PRIME`](@ref)
when N > dim K (or a group is 0), as P^k with k ≥ 1 at p ≥ 11 always is on the
complexes FpKernel builds.
"""
const _MAY_MAX_PRIME = maximum(filter(is_prime, 2:(MAX_CHAIN_DIMENSION ÷ 2)))

### -------------------------------------------------------------------------
### Surjections, over Z (ComCH's SurjectionElement, McClure–Smith convention)
### -------------------------------------------------------------------------

# A linear combination of surjections: key = (u(1), ..., u(L)) with values in
# 1..r, value = integer coefficient.
const _MaySurj = Dict{Vector{Int},Int}

# SurjectionElement.preferred_rep: a key that is not onto 1..max(key), or that
# has two equal consecutive values, is degenerate (zero).
function _may_degenerate(key::Vector{Int})
  isempty(key) && error("internal error: an empty surjection key")
  m = maximum(key)
  m >= 1 && minimum(key) >= 1 || error("internal error: surjection key $key has a value below 1")
  seen = falses(m)
  for v in key
    seen[v] = true
  end
  all(seen) || return true
  for i in 1:(length(key) - 1)
    key[i] == key[i + 1] && return true
  end
  return false
end

# Drop degenerate keys; reduce mod `torsion` (0: over Z, no reduction); drop
# zeros. Python's % and Julia's `mod` agree for a positive modulus.
function _may_clean(acc::_MaySurj, torsion::Int)
  out = _MaySurj()
  for (key, v) in acc
    _may_degenerate(key) && continue
    torsion == 0 || (v = mod(v, torsion))
    v == 0 || (out[key] = v)
  end
  return out
end

_may_add!(acc::Dict{K,Int}, key::K, v::Integer) where {K} = (acc[key] = get(acc, key, 0) + v; acc)

# SymmetricRing.rotation_element: ρ = (2, 3, ..., r, 1).
_may_rotation(r::Int) = [2:r; 1]

# SymmetricGroupElement.__mul__: (a * b)(i) = a(b(i)).
_may_compose(a::Vector{Int}, b::Vector{Int}) = [a[i] for i in b]

# SymmetricRing.transposition_element: T = ρ − 1.
_may_transposition(r::Int) = _MaySurj(_may_rotation(r) => 1, collect(1:r) => -1)

# SymmetricRing.norm_element: N = 1 + ρ + ... + ρ^{r−1}.
function _may_norm(r::Int)
  ρ, out, power = _may_rotation(r), _MaySurj(), collect(1:r)
  for _ in 1:r
    _may_add!(out, power, 1)
    power = _may_compose(power, ρ)
  end
  return out
end

# The McClure–Smith sign of the permutation `perm` acting on the surjection
# `surj` (SurjectionElement.__rmul__, `sign`): weights w(i) = (number of times
# i occurs in surj) − 1, indexed by position in perm, and the exponent is the
# sum of w(a)·w(b) over the inversions a < b, perm(a) > perm(b).
function _may_perm_sign(perm::Vector{Int}, surj::Vector{Int})
  w = [count(==(i), surj) - 1 for i in 1:maximum(surj)]
  length(w) == length(perm) ||
    error("internal error: a permutation of $(length(perm)) letters on a surjection of arity $(length(w))")
  e = 0
  for a in eachindex(perm), b in (a + 1):length(perm)
    perm[a] > perm[b] && (e += w[a] * w[b])
  end
  return iseven(e) ? 1 : -1
end

# SurjectionElement.__rmul__: the symmetric-group-ring element `ring` acting on
# `x` by relabelling values, (π·u)(i) = π(u(i)), with the McClure–Smith sign.
function _may_act(ring::_MaySurj, x::_MaySurj)
  acc = _MaySurj()
  for (k1, v1) in x, (k2, v2) in ring
    _may_add!(acc, [k2[i] for i in k1], _may_perm_sign(k2, k1) * v1 * v2)
  end
  return _may_clean(acc, 0)
end

# may_steenrod_map's s: prepend 1.
function _may_s(x::_MaySurj)
  acc = _MaySurj()
  for (k, v) in x
    _may_add!(acc, [1; k], v)
  end
  return _may_clean(acc, 0)
end

# may_steenrod_map's i, iterated: prepend 1 and shift the other values up.
function _may_i(x::_MaySurj, iterate::Int)
  for _ in 1:iterate
    acc = _MaySurj()
    for (k, v) in x
      _may_add!(acc, [1; k .+ 1], v)
    end
    x = _may_clean(acc, 0)
  end
  return x
end

# may_steenrod_map's p, iterated: delete a unique 1 and shift the other values
# down; a key with more than one 1 goes to zero.
function _may_p(x::_MaySurj, iterate::Int)
  for _ in 1:iterate
    acc = _MaySurj()
    for (k, v) in x
      count(==(1), k) == 1 || continue
      i = findfirst(==(1), k)
      _may_add!(acc, [k[1:(i - 1)] .- 1; k[(i + 1):end] .- 1], v)
    end
    x = _may_clean(acc, 0)
  end
  return x
end

# may_steenrod_map's h = s + Σ_{t=1}^{arity−2} i^t s p^t.
function _may_h(x::_MaySurj, arity::Int)
  ans = _may_s(x)
  for t in 1:(arity - 2)
    for (k, v) in _may_i(_may_s(_may_p(x, t)), t)
      _may_add!(ans, k, v)
    end
  end
  return _may_clean(ans, 0)
end

"""
    FpKernel._may_psi(arity, degree) -> Dict{Vector{Int},Int}

The May–Steenrod map at `e_degree`, over Z, McClure–Smith convention: ComCH's
`Surjection.may_steenrod_map(arity, degree, convention='McClure-Smith')`.
"""
function _may_psi(arity::Int, degree::Int)
  arity >= 2 || throw(ArgumentError("arity $arity < 2"))
  degree >= 0 || throw(ArgumentError("negative degree $degree"))
  x = _MaySurj(collect(1:arity) => 1)
  for d in 1:degree
    op = iseven(d) ? _may_norm(arity) : _may_transposition(arity)
    x = _may_h(_may_act(op, x), arity)
    length(x) <= _MAY_MAX_SURJECTIONS ||
      throw(ArgumentError("the May–Steenrod map ψ(e_$d) in arity $arity has $(length(x)) " *
                          "surjections, more than $_MAY_MAX_SURJECTIONS; refusing to go on"))
  end
  return x
end

"""
    FpKernel._may_boundary(x) -> Dict{Vector{Int},Int}

The boundary of a combination of surjections over Z, McClure–Smith convention
(ComCH's `SurjectionElement.boundary`). Used by the tests to check that `ψ` is
a chain map: `∂ψ(e_d) = T ψ(e_{d−1})` for odd `d`, `N ψ(e_{d−1})` for even `d`.
"""
function _may_boundary(x::_MaySurj)
  acc = _MaySurj()
  for (k, v) in x
    sign = 1
    for i in 1:maximum(k)
      for idx in findall(==(i), k)
        new_k = [k[1:(idx - 1)]; k[(idx + 1):end]]
        i in new_k && _may_add!(acc, new_k, v * sign)
        sign = -sign
      end
      sign = -sign
    end
  end
  return _may_clean(acc, 0)
end

# ComCH's normalising coefficient (−1)^(⌊q/2⌋ + s) · (((p−1)/2)!)^[q odd], as a
# residue mod the odd prime p. ⌊q/2⌋ floors (`fld`), as Python's // does.
function _may_coefficient(p::Int, s::Int, q::Int)
  e = fld(q, 2) + s
  c = iseven(e) ? 1 : -1
  if isodd(q)
    f = 1
    for j in 2:((p - 1) ÷ 2)          # ((p−1)/2)! mod p, without overflow
      f = mod(f * j, p)
    end
    c *= f
  end
  return mod(c, p)
end

"""
    FpKernel._may_representative_psq(p, s, q) -> (surjections mod p, degree, coefficient)

ComCH's `Surjection.steenrod_operation_representative(p, s, q)` (McClure–Smith,
no Bockstein), in ComCH's own homological arguments: the May–Steenrod map at
`e_d` with `d = s − q` (p = 2) or `(2s − q)(p − 1)` (odd p), reduced mod p and
times the normalising coefficient (returned as a residue). For a negative `d`
the surjections are empty, as ComCH returns zero. [`steenrod_chain`](@ref) uses
it with `s = −k`, `q = −n`.
"""
function _may_representative_psq(p::Int, s::Int, q::Int)
  _check_prime(p)                               # p <= MAX_PRIME first, then prime
  if p == 2
    coeff, degree = 1, s - q
  else
    coeff, degree = _may_coefficient(p, s, q), (2s - q) * (p - 1)
  end
  degree < 0 && return _MaySurj(), degree, coeff
  el = _may_clean(_may_psi(p, degree), p)
  return _may_clean(_MaySurj(key => coeff * v for (key, v) in el), p), degree, coeff
end

### -------------------------------------------------------------------------
### The action on the standard simplex
### -------------------------------------------------------------------------

# The McClure–Smith sign of one summand (compute_sign): the surjection `k1` of
# length L, the intervals [c[t], c[t+1]] for t = 1..L, each weighted by its
# dimension mod 2. The exponent is (1) the Koszul sign of the stable sort of
# the intervals by fibre: Σ w(a)w(b) over a < b with k1[a] > k1[b]; plus (2)
# the action sign: walking the intervals in sorted order (by fibre, then
# position), for every one whose fibre equals its predecessor's, the total
# weight of the intervals before it in that order.
function _may_sign(k1::Vector{Int}, c::Vector{Int})
  L = length(k1)
  e = 0
  for a in 1:L
    (c[a + 1] - c[a]) & 1 == 1 || continue
    for b in (a + 1):L
      k1[a] > k1[b] && (c[b + 1] - c[b]) & 1 == 1 && (e += 1)
    end
  end
  before, prev = 0, 0
  for j in 1:maximum(k1), t in 1:L
    k1[t] == j || continue
    prev == j && (e += before)
    before += (c[t + 1] - c[t]) & 1
    prev = j
  end
  return iseven(e) ? 1 : -1
end

# The factors of the summand of surjection k1 (arity r) at the cut points c:
# factor j joins the intervals [c[t], c[t+1]] with k1[t] == j, in order.
function _may_factors(k1::Vector{Int}, r::Int, c::Vector{Int})
  F = [Int[] for _ in 1:r]
  for t in eachindex(k1)
    append!(F[k1[t]], c[t]:c[t + 1])
  end
  return F
end

function _may_emit!(acc::Dict{Vector{Vector{Int}},Int}, k1::Vector{Int}, r::Int, v1::Int,
                   c::Vector{Int}, p::Int)
  sign = p == 2 ? 1 : _may_sign(k1, c)
  F = _may_factors(k1, r, c)
  acc[F] = mod(get(acc, F, 0) + sign * v1, p)
  return nothing
end

# Interval t of surjection k1 starts at c[t]; choose its end c[t+1]. sizes[j]
# and lastv[j] are the vertex count and the last vertex of factor j so far.
function _may_cut!(acc, k1::Vector{Int}, r::Int, v1::Int, t::Int, c::Vector{Int},
                  sizes::Vector{Int}, lastv::Vector{Int}, N::Int, m::Int, p::Int)
  L, j, a = length(k1), k1[t], c[t]
  lastv[j] == a && return nothing       # factor j would repeat vertex a: degenerate
  s0, l0 = sizes[j], lastv[j]
  for b in (t == L ? N : a):N
    sz = s0 + (b - a + 1)
    sz > m && break                     # factor j would exceed m vertices
    sizes[j], lastv[j], c[t + 1] = sz, b, b
    if t < L
      _may_cut!(acc, k1, r, v1, t + 1, c, sizes, lastv, N, m, p)
    elseif all(==(m), sizes)
      _may_emit!(acc, k1, r, v1, c, p)
    end
  end
  sizes[j], lastv[j] = s0, l0
  return nothing
end

"""
    FpKernel._may_action!(acc, k1, v1, N, m, p) -> acc

Add to `acc` (factor lists => residue mod p) the action of `v1·k1` on the top
simplex of `[0..N]`, keeping only the non-degenerate summands whose every factor
has exactly `m` vertices (depth first, pruned).
"""
function _may_action!(acc::Dict{Vector{Vector{Int}},Int}, k1::Vector{Int}, v1::Int,
                     N::Int, m::Int, p::Int)
  L, r = length(k1), maximum(k1)
  c = zeros(Int, L + 1)
  c[L + 1] = N
  _may_cut!(acc, k1, r, v1, 1, c, zeros(Int, r), fill(-1, r), N, m, p)
  return acc
end

"""
    FpKernel._may_action_unfiltered(surj, N, p) -> Dict{Vector{Vector{Int}},Int}

The literal port of ComCH's simplicial action of `surj` (surjections => residues
mod p) on `Simplicial.standard_element(N, torsion=p)`: every cut of `[0..N]`,
every non-degenerate summand, coefficients summed mod p, zeros dropped, nothing
filtered. For the tests; [`steenrod_chain`](@ref) uses the pruned `_may_action!`.
"""
function _may_action_unfiltered(surj::_MaySurj, N::Int, p::Int)
  acc = Dict{Vector{Vector{Int}},Int}()
  for (k1, v1) in surj
    L, r = length(k1), maximum(k1)
    L >= 2 || error("internal error: a surjection of length $L")
    cuts = zeros(Int, L - 1)                # non-decreasing in 0:N, every one in turn
    c = zeros(Int, L + 1)
    c[L + 1] = N
    while true
      c[2:L] .= cuts
      F = _may_factors(k1, r, c)
      if all(f -> all(i -> f[i] < f[i + 1], 1:(length(f) - 1)), F)
        sign = p == 2 ? 1 : _may_sign(k1, c)
        acc[F] = mod(get(acc, F, 0) + sign * v1, p)
      end
      i = L - 1
      while i >= 1 && cuts[i] == N
        i -= 1
      end
      i == 0 && break
      cuts[i] += 1
      cuts[(i + 1):end] .= cuts[i]
    end
  end
  filter!(kv -> kv.second != 0, acc)
  return acc
end

### -------------------------------------------------------------------------
### The chains
### -------------------------------------------------------------------------

# Validate (p, k, n) and return the image degree N and the surjection degree d.
# Throws an ArgumentError for a p above MAX_PRIME (checked before primality is
# tested: trial division of a prime near typemax(Int) takes a second, and before
# is_prime was made overflow-safe it never returned), a non-prime p, a negative
# k or n, a negative surjection degree (instability: k > n at p = 2, 2k > n at
# odd p, where the operation is zero on degree-n classes and ComCH returns the
# zero surjection; a caller records such a slot as zero by degree instead), and
# an N or d that does not fit in an Int. Instability is decided by comparing k with n (at odd p,
# k > n ÷ 2, which for integers is 2k > n), never by a product that could
# overflow, and N and d are formed in checked arithmetic: in wrapping arithmetic
# an absurd k made an unstable request stable (k = 2^62 + 1 at p = 3 gave d = 0
# and the chain of P^1), and an absurd n made N negative, past every size check
# and into a build that never returned. N > MAX_CHAIN_DIMENSION is not refused
# here: power_cochain and power_matrix return zero when N > dim K, and only
# building a chain refuses it (_may_check_size).
function _may_degrees(p::Integer, k::Integer, n::Integer)
  _check_prime(p)                               # p <= MAX_PRIME first, then prime
  k >= 0 || throw(ArgumentError("negative operation index k = $k"))
  n >= 0 || throw(ArgumentError("negative cochain degree n = $n"))
  if p == 2
    k > n && throw(ArgumentError("Sq^$k on degree $n: k > n, so the operation is zero by instability " *
                                 "(the surjection degree n − k = $(big(n) - k) is negative)"))
  else
    k > n ÷ 2 && throw(ArgumentError("P^$k on degree $n at p = $p: 2k > n, so the operation is zero by " *
                                     "instability (the surjection degree (n − 2k)(p − 1) = " *
                                     "$((big(n) - 2 * big(k)) * (big(p) - 1)) is negative)"))
  end
  max(p, k, n) <= typemax(Int) ||
    throw(ArgumentError("(p, k, n) = ($p, $k, $n) does not fit in an Int"))
  p, k, n = Int(p), Int(k), Int(n)
  N, d = try
    # stable: k <= n (p = 2) or 2k <= n (odd p), so n − k and 2k cannot overflow
    p == 2 ? (Base.Checked.checked_add(n, k), n - k) :
             (Base.Checked.checked_add(n, Base.Checked.checked_mul(2k, p - 1)),
              Base.Checked.checked_mul(n - 2k, p - 1))
  catch err
    err isa OverflowError || rethrow()
    throw(ArgumentError((p == 2 ? "Sq^$k on degree $n: the image degree N = n + k" :
                         "P^$k on degree $n at p = $p: the image degree N = n + 2k(p − 1) or the " *
                         "surjection degree (n − 2k)(p − 1)") * " does not fit in an Int"))
  end
  return N, d
end

function _may_check_size(p::Int, k::Int, n::Int, N::Int, d::Int)
  N <= MAX_CHAIN_DIMENSION ||
    throw(ArgumentError("the chain for (p, k, n) = ($p, $k, $n) lives on the $N-simplex; " *
                        "FpKernel builds them up to MAX_CHAIN_DIMENSION = $MAX_CHAIN_DIMENSION, the " *
                        "largest dimension of a complex it builds"))
  L = big(p) + d                       # in BigInt: p + d may exceed typemax(Int) (k = 0, a huge p)
  cuts = binomial(big(N) + L - 1, L - 1)
  cuts <= _MAY_MAX_WORK ||
    throw(ArgumentError("the chain for (p, k, n) = ($p, $k, $n) would consider $cuts cuts of the " *
                        "$N-simplex per surjection, more than $_MAY_MAX_WORK; refusing"))
  p <= _MAY_MAX_PRIME ||
    throw(ArgumentError("the chain for (p, k, n) = ($p, $k, $n) has p = $p factors; FpKernel builds chains " *
                        "only up to FpKernel._MAY_MAX_PRIME = $_MAY_MAX_PRIME, the largest prime p with " *
                        "2p <= MAX_CHAIN_DIMENSION (every P^k with k >= 1 needs N >= 2p; above it only P^0 " *
                        "is left, and its construction is not bounded by the work bounds); refusing"))
  return Int(cuts)
end

# Throws an ErrorException unless `c` has the shape every chain must have.
function _may_check_chain(c::SteenrodChain)
  for (t, (coef, Fs)) in enumerate(c.terms)
    1 <= coef <= c.p - 1 || error("internal error: term $t has coefficient $coef, not a residue in 1:$(c.p - 1)")
    length(Fs) == c.p || error("internal error: term $t has $(length(Fs)) factors, not p = $(c.p)")
    for F in Fs
      length(F) == c.n + 1 ||
        error("internal error: term $t has a factor $F of $(length(F)) vertices, not n + 1 = $(c.n + 1)")
      all(i -> F[i] < F[i + 1], 1:(length(F) - 1)) && first(F) >= 0 && last(F) <= c.N ||
        error("internal error: term $t has a factor $F that is not a face of [0..$(c.N)]")
    end
    t == 1 || isless(c.terms[t - 1][2], Fs) ||
      error("internal error: terms $(t - 1) and $t are not strictly increasing")
  end
  return c
end

"""
    FpKernel._build_steenrod_chain(p, k, n) -> SteenrodChain

[`steenrod_chain`](@ref) without the cache: builds the chain every time (for
timing it).
"""
function _build_steenrod_chain(p::Integer, k::Integer, n::Integer)
  N, d = _may_degrees(p, k, n)
  p, k, n = Int(p), Int(k), Int(n)
  cuts = _may_check_size(p, k, n, N, d)
  N + d == p * n || error("internal error: N + d = $(N + d), not p·n = $(p * n)")
  surj, degree, _ = _may_representative_psq(p, -k, -n)
  degree == d || error("internal error: surjection degree $degree, expected $d")
  big(length(surj)) * cuts <= _MAY_MAX_WORK ||
    throw(ArgumentError("the chain for (p, k, n) = ($p, $k, $n) would consider " *
                        "$(length(surj)) × $cuts (surjection, cut) pairs, more than $_MAY_MAX_WORK; refusing"))
  acc = Dict{Vector{Vector{Int}},Int}()
  for (k1, v1) in surj
    length(k1) == p + d && maximum(k1) == p ||
      error("internal error: surjection $k1 has the wrong arity or degree")
    _may_action!(acc, k1, v1, N, n + 1, p)
  end
  terms = Tuple{Int,Vector{Vector{Int}}}[(v, F) for (F, v) in acc if v != 0]
  sort!(terms; by = last)
  return _may_check_chain(SteenrodChain(p, k, n, N, terms))
end

const _MAY_CACHE = Dict{NTuple{3,Int},SteenrodChain}()
const _MAY_LOCK = ReentrantLock()

# The memoised chain itself, shared: for the evaluators in powers.jl, which
# only read it. Everything else gets a copy from `steenrod_chain`.
function _may_shared_chain(p::Integer, k::Integer, n::Integer)
  _may_degrees(p, k, n)                       # validate before taking the lock
  key = (Int(p), Int(k), Int(n))
  return lock(_MAY_LOCK) do
    get!(() -> _build_steenrod_chain(key...), _MAY_CACHE, key)
  end
end

"""
    steenrod_chain(p, k, n) -> SteenrodChain

The May–Steenrod chain of `Sq^k` (p = 2; surjection degree `n − k`, on the
`(n + k)`-simplex) or of `P^k` (odd p; surjection degree `(n − 2k)(p − 1)`, on
the `(n + 2k(p − 1))`-simplex) on degree-`n` cochains: ComCH's
`Steenrod.chain_operations(p, -k, -n, bockstein=False, shape='simplex',
convention='McClure-Smith')`, built natively (see the header of
maysteenrod.jl): no Bockstein, McClure–Smith signs, homogeneous summands only,
ComCH's normalising coefficient `(−1)^(⌊q/2⌋ + s)·(((p−1)/2)!)^[q odd]`
(`q = −n`, `s = −k`, floor division) included in the coefficients.

Throws an `ArgumentError` for a `p` above [`MAX_PRIME`](@ref) (refused before
primality is tested), a `p` that is not prime, a negative `k` or `n`,
a negative surjection degree (instability: `k > n` at p = 2, `2k > n` at odd p,
decided by comparison, so an absurd `k` never wraps into a stable one; the
operation is zero there, and is not represented by an empty chain), an image
degree or surjection degree that does not fit in an `Int`, an image degree above
[`MAX_CHAIN_DIMENSION`](@ref), a `p` above `FpKernel._MAY_MAX_PRIME` = 7 (the
largest prime with 2p ≤ `MAX_CHAIN_DIMENSION`: every `P^k` with k ≥ 1 needs
N ≥ 2p, so above it only `P^0` is left, and its construction escapes the other
bounds), or a construction beyond the internal work
bounds: more than `FpKernel._MAY_MAX_SURJECTIONS` = 10^5 surjections in the
May–Steenrod map ψ, or more than `FpKernel._MAY_MAX_WORK` = 10^9 (surjection,
cut) pairs in its action. The work bounds also refuse some stable requests with
`N` far below 15, such as `P^0` at p = 7 on degree 2, or at p = 5 on degree 4
(none that the catalogue or the suspension tests need). With these bounds every
request is built or refused within about a second. `k = 0` is allowed
(`Sq^0`, `P^0`, at p ≤ 7).

Memoised: each `(p, k, n)` is built once per session (a module-level `Dict`
behind a lock), and every call returns a fresh copy, so a caller may modify
what it gets without affecting later calls or [`power_cochain`](@ref).
"""
steenrod_chain(p::Integer, k::Integer, n::Integer) = deepcopy(_may_shared_chain(p, k, n))

# The compact JSON of the terms, `json.dumps(terms, separators=(",", ":"))`:
# [[c,[[F_1],...,[F_p]]],...] with no spaces.
function _may_terms_json(terms::Vector{Tuple{Int,Vector{Vector{Int}}}})
  io = IOBuffer()
  print(io, '[')
  for (t, (c, Fs)) in enumerate(terms)
    t > 1 && print(io, ',')
    print(io, '[', c, ",[")
    for (j, F) in enumerate(Fs)
      j > 1 && print(io, ',')
      print(io, '[')
      join(io, F, ',')
      print(io, ']')
    end
    print(io, "]]")
  end
  print(io, ']')
  return String(take!(io))
end

"""
    chain_terms_sha256(c::SteenrodChain) -> String

The lowercase hex SHA-256 of the compact JSON of `c`'s terms,
`[[c, [F_1, ..., F_p]], ...]` with no spaces (Python's
`json.dumps(terms, separators=(",", ":"))`, and `JSON3.write`): the
`terms_sha256` of the reference table `data/steenrod_chains/p{p}_k{k}_n{n}.json`.
"""
chain_terms_sha256(c::SteenrodChain) = sha256_hex(_may_terms_json(c.terms))
