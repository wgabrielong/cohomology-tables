#=
The record checks (Stage 4): identities that the operations of a Steenrod
record must satisfy, evaluated on the record's own content. They fill the
record's `checks` field, name => "pass" | "fail" | "not_applicable". The
definitions are those of docs/STEENROD.md, section Checks; this header states
how they are evaluated.

What the checks read.

* The operations come from the record being built: its `slots` ledger and its
  `operations` entries, exactly as they will be written, so a check verifies
  the record's content, not a separate recomputation (and a test can forge one
  coefficient and watch a check fail). A `zero_by_degree` slot is the zero
  matrix; Sq^0 and P^0 are the identity. No instance ever needs a slot above
  the dimension. An instance that needs a `not computed` slot is skipped: it is
  counted, never compared, and not substantive. Only a stable slot can be
  `not computed`: an unstable one is `zero_by_degree` (the record
  specification), and a record that marks one otherwise is refused, so that no
  instance is skipped on a slot whose value is known to be 0.
* At p = 2, `manifold.closed`, and the Wu and Stiefel–Whitney classes v_0..v_D
  and w_0..w_D, come from the record too: its `wu` and `stiefel_whitney`.
* Products of basis classes come from the ring record's `structure_constants`
  when `structure_constants_complete` is true (`stored_products`, gate.jl; a pair
  it omits has product 0; the gate's check 4 has compared every pair with
  FpKernel's own products), otherwise from `cup(S, (a, i), (b, j))`, memoised for
  the record. A product of two vectors is the bilinear extension; no instance
  forms a product of degree above D.
* Integral homology comes from the homology record (`<stem>.homology.Z.json`):
  the invariant factors of H_n(K; Z) and the group in the top degree.
* `sq1_equals_bockstein` alone recomputes something: β_2 of each stored
  representative by bockstein.jl's integral lift, a second route to Sq^1.

Instances, liveness and status. Each check runs over a finite set of
instances. A term (a composite of operations and products applied to basis
classes) is live when every group it passes through is non-zero (source,
intermediate groups, target) and no operation in it is zero by instability at
the degree it is applied to (Sq^k on H^m with k > m; P^k on H^m with 2k > m).
An instance is substantive when three things hold: its target group is
non-zero; at least one term on either side of it is live; and it is not a
diagonal tautology. A diagonal tautology is an instance with x = y whose two
sides vanish identically by graded commutativity of the products, whatever the
operations are. There are exactly three:

* cartan (p = 2) with x = y, k odd and x·x = 0: the left side is Sq^k 0, and
  the right side's terms (i, j) and (j, i) cancel;
* beta_derivation with x = y and |x| odd: then x·x = 0, and
  β(x)·x − x·β(x) = 0;
* cartan_p1 with x = y and |x| odd: then x·x = 0, and P^1x·x + x·P^1x = 0.

A non-substantive instance cannot be made to fail by the record's own data
(its operations, wu and stiefel_whitney): it is 0 = 0 for degree reasons, or a
diagonal tautology. It is still evaluated, and a mismatch in it is still a
failure. The rank checks (3 and 10) also compare with the homology record: a
degree that is not substantive there fails if the homology record predicts a
non-zero rank. Every instance in the set is evaluated, substantive or not, and
the status is `fail` if some instance does not hold, `pass` if none fails and
at least one is substantive, and `not_applicable` if none fails and none is
substantive, or the check's precondition (stated below) does not hold.

Liveness is decided by degrees (which groups are non-zero), not by the values
of the products, so a substantive instance need not be one that can fail: an
instance whose live terms all pass through products that vanish on the classes
involved cannot fail either. Two examples of cartan at p = 2: on T^4,
Sq^2(x·x) for x in H^1, where x·x = 0 and every square in H^2(T^4; F_2) is 0;
on S^2 + S^4 + S^6, Sq^2(x·x) for x in H^2, where x·x = 0, H^3 = 0 and
x·H^4 = H^4·x = 0. A pass says that a substantive instance was compared and
none failed, not that some instance could have failed: whether every pass on a
set of records could have failed is measured by forging their data, not
implied by these rules.

p = 2, eleven checks: 1 to 9, then 15 and 16 (D = dim K, H^m = H^m(K; F_2)
with its stored basis, x and y basis classes):

1. sq_top_equals_square: Sq^n x = x·x for x in H^n, n >= 1, 2n <= D;
   substantive iff H^2n != 0.
2. sq1_equals_bockstein: Sq^1 x (the record) = β x (bockstein.jl) for x in
   H^n, 1 <= n <= D - 1; substantive iff H^(n+1) != 0.
3. sq1_rank_matches_torsion: for 1 <= n <= D - 1, rank Sq^1 : H^n -> H^(n+1)
   = the number of invariant factors f of H_n(K; Z) with v_2(f) = 1;
   substantive iff H^n, H^(n+1) != 0; a mismatch in any degree fails.
4. adem_sq1_sq1: Sq^1 Sq^1 x = 0 for x in H^n, n >= 1, n + 2 <= D;
   substantive iff H^n, H^(n+1), H^(n+2) != 0.
5. adem_sq1_sq2: Sq^1 Sq^2 x = Sq^3 x for x in H^n, n + 3 <= D; substantive
   iff H^(n+3) != 0 and (n >= 2 and H^(n+2) != 0, or n >= 3).
6. adem_sq2_sq2: Sq^2 Sq^2 x = Sq^3 Sq^1 x for x in H^n, n + 4 <= D;
   substantive iff H^(n+4) != 0 and n >= 2 and (H^(n+2) != 0 or H^(n+1) != 0).
7. cartan: Sq^k(x·y) = Σ_{i+j=k, 0<=i<=a, 0<=j<=b} Sq^i x · Sq^j y for x in
   H^a, y in H^b, a, b >= 1, 1 <= k <= a + b, a + b + k <= D; substantive iff
   H^(a+b+k) != 0 and (H^(a+b) != 0, or H^(a+i), H^(b+j) != 0 for some term),
   and not (x = y, k odd and x·x = 0).
8. sw_top_equals_euler_char (precondition: manifold.closed, D >= 1): the
   coordinate of w_D in H^D = F_2 is χ(K) mod 2, χ = Σ_d (-1)^d dim H^d(K; F_2)
   from the stored basis sizes; one instance, substantive. For odd D both sides
   are 0 whatever the operations are (in w_D = Σ_{i+j=D, j<=i} Sq^j v_i every
   v_i with i > D/2 is 0 by instability; χ = 0 by Poincaré duality), so there
   the instance confirms only that the stored w_D is 0.
9. w1_zero_iff_orientable (precondition: manifold.closed, D >= 1, H^1 != 0):
   w_1 = 0 iff the homology record's group in degree D is "Z"; one instance,
   substantive.
15. wu_definition (precondition: manifold.closed; D >= 0, so the point is
    included): <v_k·y, [K]> = <Sq^k y, [K]> for 0 <= k <= D and each y in
    H^(D-k), where <z, [K]> is the coordinate of z in H^D = F_2, v_k is the
    record's wu in degree k, Sq^k y comes from the record's operations (Sq^0 =
    id; a zero_by_degree slot gives 0) and the product from the product source;
    substantive iff H^k, H^(D-k) != 0. It reads every coefficient of wu: v_k
    pairs non-degenerately with H^(D-k).
16. sw_equals_sq_of_wu (precondition: manifold.closed): w_m = Σ_{i+j=m,
    0<=j<=i} Sq^j v_i for 0 <= m <= D, where w_m is the record's
    stiefel_whitney in degree m, v_i its wu, Sq^j comes from its operations and
    Sq^0 = id; substantive iff H^m != 0. It reads every coefficient of
    stiefel_whitney.

With 15 and 16 every stored Wu and Stiefel–Whitney coefficient is read by some
check: 8 and 9 compare w with facts from outside the record (χ and
orientability), 15 and 16 tie wu and stiefel_whitney to the record's Sq
matrices and products. A record whose manifold.closed is true must have the
cohomology of a closed F_2-homology manifold, H^D = F_2 and dim H^k =
dim H^(D-k) (Poincaré duality; so every instance of 15 is substantive), and
wu and stiefel_whitney lists for the degrees 0..D; one whose manifold.closed
is false must have both "not_applicable". Otherwise the record is refused.

Odd p, five checks:

10. beta_rank_matches_torsion: as 3, with β and v_p, but for 0 <= n <= D - 1
    (at n = 0 the expected rank is 0, since H_0(K; Z) is free); check 3 keeps
    1 <= n, since at p = 2, Sq^1 on H^0 is zero by instability.
11. beta_beta_zero: β β x = 0 for x in H^n, n >= 1, n + 2 <= D; substantive
    iff H^n, H^(n+1), H^(n+2) != 0.
12. beta_derivation: β(x·y) = β(x)·y + (-1)^a x·β(y) for x in H^a, y in H^b,
    a, b >= 1, a + b + 1 <= D; substantive iff H^(a+b+1) != 0, one of
    H^(a+b), H^(a+1), H^(b+1) != 0, and not (x = y with a odd).
13. p_top_equals_power: P^k x = x^p = x·(x·(⋯·x)) for k >= 1, x in H^2k,
    2kp <= D; substantive iff H^2kp != 0.
14. cartan_p1: P^1(x·y) = P^1 x·y + x·P^1 y for x in H^a, y in H^b, a, b >= 1,
    a + b + 2(p-1) <= D; substantive iff the target is non-zero, (H^(a+b)
    != 0, or a >= 2 and H^(a+2(p-1)) != 0, or b >= 2 and H^(b+2(p-1)) != 0),
    and not (x = y with a odd).

API: `steenrod_check_details(record, S, rec, H)` (a `RecordCheck` per check,
in the order above: 1 to 9, 15, 16 at p = 2; 10 to 14 at odd p),
`steenrod_checks(record, S, rec, H)` (name => status, for the record),
`record_check_summary(c)`, `steenrod_check_names(p)`, `STEENROD_CHECK_NAMES_2`,
`STEENROD_CHECK_NAMES_ODD`. A record whose shape the checks cannot read (a slot
or entry missing, misplaced or malformed; a slot whose status is not
`zero_by_degree` exactly when it is unstable; at p = 2 a manifold, wu or
stiefel_whitney as above; inputs of another complex or prime) is refused with
an `ArgumentError`, never scored.
=#

"""
    STEENROD_CHECK_NAMES_2

The names of the eleven checks of a Steenrod record over F_2, in the order of
their definitions (docs/STEENROD.md, section Checks: checks 1 to 9, then 15 and
16): `sq_top_equals_square`, `sq1_equals_bockstein`, `sq1_rank_matches_torsion`,
`adem_sq1_sq1`, `adem_sq1_sq2`, `adem_sq2_sq2`, `cartan`,
`sw_top_equals_euler_char`, `w1_zero_iff_orientable`, `wu_definition`,
`sw_equals_sq_of_wu`. A computed record at p = 2 has exactly these keys in
`checks`.
"""
const STEENROD_CHECK_NAMES_2 = ("sq_top_equals_square", "sq1_equals_bockstein", "sq1_rank_matches_torsion",
                                "adem_sq1_sq1", "adem_sq1_sq2", "adem_sq2_sq2", "cartan",
                                "sw_top_equals_euler_char", "w1_zero_iff_orientable",
                                "wu_definition", "sw_equals_sq_of_wu")

"""
    STEENROD_CHECK_NAMES_ODD

The names of the five checks of a Steenrod record over F_p, p odd, in the order
of their definitions: `beta_rank_matches_torsion`, `beta_beta_zero`,
`beta_derivation`, `p_top_equals_power`, `cartan_p1`.
"""
const STEENROD_CHECK_NAMES_ODD = ("beta_rank_matches_torsion", "beta_beta_zero", "beta_derivation",
                                  "p_top_equals_power", "cartan_p1")

"""
    steenrod_check_names(p) -> Tuple

[`STEENROD_CHECK_NAMES_2`](@ref) for p = 2, [`STEENROD_CHECK_NAMES_ODD`](@ref)
for an odd prime; an `ArgumentError` for anything that is not a prime (or
exceeds [`MAX_PRIME`](@ref)).
"""
steenrod_check_names(p::Integer) = _check_prime(p) == 2 ? STEENROD_CHECK_NAMES_2 : STEENROD_CHECK_NAMES_ODD

"""
    RecordCheck

The outcome of one record check, as [`steenrod_check_details`](@ref) returns it:

* `name`          -- the check's name (one of [`steenrod_check_names`](@ref))
* `status`        -- `"pass"`, `"fail"` or `"not_applicable"`: what the record stores
* `n_instances`   -- the instances in the check's set (skipped ones included)
* `n_substantive` -- those that were substantive (and compared)
* `n_failed`      -- those that did not hold
* `n_skipped`     -- those not compared because a slot they need is `not computed`
* `first_failure` -- one line on the first instance that failed, naming the
                     classes by their stored labels; `""` when none failed
* `note`          -- why the check's precondition does not hold (then the status
                     is `not_applicable` and there are no instances); `""` otherwise

The record stores only the status; the driver prints the rest for a failed check.
"""
struct RecordCheck
  name::String
  status::String
  n_instances::Int
  n_substantive::Int
  n_failed::Int
  n_skipped::Int
  first_failure::String
  note::String
end

"""
    record_check_summary(c::RecordCheck) -> String

One line on `c`: its name, status and counts, then the precondition that does
not hold, or the first failure.
"""
function record_check_summary(c::RecordCheck)
  s = "$(c.name): $(c.status) ($(c.n_instances) instance$(c.n_instances == 1 ? "" : "s"), " *
      "$(c.n_substantive) substantive, $(c.n_failed) failed" *
      (c.n_skipped > 0 ? ", $(c.n_skipped) skipped (a slot not computed)" : "") * ")"
  isempty(c.note) || (s *= "; " * c.note)
  isempty(c.first_failure) || (s *= "; first failure: " * c.first_failure)
  return _oneline(s)
end

### -------------------------------------------------------------------------
### Counting instances
### -------------------------------------------------------------------------

mutable struct _CheckTally
  n::Int
  substantive::Int
  failed::Int
  skipped::Int
  first::String
end
_CheckTally() = _CheckTally(0, 0, 0, 0, "")

# One instance, evaluated: `holds` whether it held; `why()` describes it, called
# only for the first failure.
function _instance!(t::_CheckTally, substantive::Bool, holds::Bool, why)
  t.n += 1
  substantive && (t.substantive += 1)
  if !holds
    t.failed += 1
    t.failed == 1 && (t.first = _oneline(why()))
  end
  return nothing
end

# One instance that needs a slot `not computed`: counted, not compared, not substantive.
function _skipped!(t::_CheckTally, n::Int = 1)
  t.n += n
  t.skipped += n
  return nothing
end

function _check_result(name::AbstractString, t::_CheckTally)
  status = t.failed > 0 ? "fail" : t.substantive > 0 ? "pass" : "not_applicable"
  return RecordCheck(String(name), status, t.n, t.substantive, t.failed, t.skipped, t.first, "")
end

_precondition_fails(name::AbstractString, why::AbstractString) =
  RecordCheck(String(name), "not_applicable", 0, 0, 0, 0, "", "precondition: " * why)

### -------------------------------------------------------------------------
### What the checks read: the record's operations, products, the homology
### -------------------------------------------------------------------------

const _ProductKey = Tuple{Tuple{Int,Int},Tuple{Int,Int}}

struct _CheckContext
  p::Int
  D::Int
  h::Vector{Int}                         # h[m+1] = dim H^m(K; F_p), m = 0..D
  labels::Vector{Vector{String}}         # the stored labels
  ops::Dict{Tuple{String,Int,Int},Union{Nothing,Matrix{Int}}}   # (op, k, n); beta has k = 0
  S::StoredCohomology
  stored::Union{Nothing,Dict{_ProductKey,Vector{Int}}}          # complete structure constants
  memo::Dict{_ProductKey,Vector{Int}}                           # FpKernel's products otherwise
end

_dimh(c::_CheckContext, m::Int) = 0 <= m <= c.D ? c.h[m + 1] : 0
_lab(c::_CheckContext, d::Int, i::Int) = c.labels[d + 1][i]
_unit(c::_CheckContext, d::Int, i::Int) = [Int(j == i) for j in 1:_dimh(c, d)]
_opname(op::AbstractString, k::Int) = op == "beta" ? "beta" : "$op^$k"

# The matrix of op^k on H^n read from the record (k = 0 for beta), the identity
# for Sq^0 and P^0, or `nothing` for a slot `not computed`.
function _op(c::_CheckContext, op::String, k::Int, n::Int)
  if k == 0 && op != "beta"
    d = _dimh(c, n)
    return [Int(i == j) for i in 1:d, j in 1:d]
  end
  key = (op, k, n)
  haskey(c.ops, key) ||
    throw(ArgumentError("the record has no slot for $(_opname(op, k)) on H^$n, which a check needs"))
  return c.ops[key]
end

_apply(c::_CheckContext, M::Matrix{Int}, v::AbstractVector{Int}) = mod.(M * v, c.p)

# The product of the i-th class of degree a and the j-th of degree b (a + b <= D).
function _basis_product(c::_CheckContext, a::Int, i::Int, b::Int, j::Int)
  a + b <= c.D || error("internal error: a check formed a product of degree $(a + b) > D = $(c.D)")
  key = ((a, i), (b, j))
  isnothing(c.stored) || return get(() -> zeros(Int, _dimh(c, a + b)), c.stored, key)
  return get!(c.memo, key) do
    v = cup(c.S, (a, i), (b, j))
    length(v) == _dimh(c, a + b) ||
      error("internal error: the product of $(_lab(c, a, i)) and $(_lab(c, b, j)) has $(length(v)) " *
            "coordinates for $(_dimh(c, a + b)) classes")
    v
  end
end

# The bilinear extension: the product of the degree-a vector x and the degree-b vector y.
function _product(c::_CheckContext, a::Int, x::AbstractVector{Int}, b::Int, y::AbstractVector{Int})
  (length(x) == _dimh(c, a) && length(y) == _dimh(c, b)) ||
    error("internal error: vectors of lengths $(length(x)), $(length(y)) in degrees $a, $b")
  out = zeros(Int, _dimh(c, a + b))
  for i in eachindex(x), j in eachindex(y)
    (x[i] == 0 || y[j] == 0) && continue
    out .+= (x[i] * y[j]) .* _basis_product(c, a, i, b, j)
  end
  return mod.(out, c.p)
end

_int_field(x) = x isa Integer && !(x isa Bool)

# The value of the key `f` of the slot or entry `d` (named `w` in a refusal),
# which must be present; the caller checks the value. Comparisons of such
# values use `isequal`, so that no value (a `missing` in a Dict built by hand,
# say) can make a comparison throw anything but the refusal's ArgumentError.
function _required(d::AbstractDict, f::String, w::String)
  haskey(d, f) || throw(ArgumentError("$w has no \"$f\""))
  return d[f]
end

# The operations of the record as matrices, from `slots` and `operations`,
# checked for shape: every slot of the record is (op, k, n) once, with the image
# degree its op gives and at most D; `zero_by_degree` exactly on unstable slots
# (the zero matrix), so an unstable slot `computed` or `not computed` is refused
# as a stable one `zero_by_degree` is; a computed slot has one entry per source
# class, in place, labelled as stored, with one residue per target class; a
# `not computed` slot (`nothing`, stable) has no entries. A key missing from a
# slot or an entry, or a value of the wrong kind, is refused with an
# ArgumentError naming the slot or entry.
function _record_operations(r::AbstractDict, p::Int, D::Int, h::Vector{Int}, labels)
  dimh(m) = 0 <= m <= D ? h[m + 1] : 0
  ops = Dict{Tuple{String,Int,Int},Union{Nothing,Matrix{Int}}}()
  image = Dict{Tuple{String,Int,Int},Int}()
  todo = Dict{Tuple{String,Int,Int},BitVector}()
  slots = get(r, "slots", nothing)
  slots isa AbstractVector || throw(ArgumentError("the record has no slots list"))
  for (t, s) in enumerate(slots)
    w = "slots[$(t - 1)]"
    s isa AbstractDict || throw(ArgumentError("$w is not an object"))
    op, kk, n, m, st = (_required(s, f, w) for f in ("op", "k", "degree", "image_degree", "status"))
    (_int_field(n) && _int_field(m) && n >= 0) ||
      throw(ArgumentError("$w: degree $(repr(n)), image_degree $(repr(m))"))
    # Every slot has its image degree at most D, so n <= D and k <= D. Refusing larger
    # values first keeps n + k and n + 2k(p - 1) from overflowing: otherwise a forged
    # Sq^(typemax) on H^1, given the wrapped image degree, would pass both comparisons below.
    n <= D || throw(ArgumentError("$w: degree $n > D = $D"))
    if p == 2
      (isequal(op, "Sq") && _int_field(kk) && kk >= 1) ||
        throw(ArgumentError("$w: $(repr(op))^$(repr(kk)) is not an operation at p = 2"))
      kk <= D || throw(ArgumentError("$w: Sq^$kk on H^$n has image degree above D = $D"))
      k, want, unstable = Int(kk), n + kk, kk > n
    elseif isequal(op, "beta")
      kk === nothing || throw(ArgumentError("$w: beta has k = $(repr(kk)), not null"))
      k, want, unstable = 0, n + 1, false
    elseif isequal(op, "P")
      (_int_field(kk) && kk >= 1) || throw(ArgumentError("$w: P^$(repr(kk)) is not an operation"))
      kk <= D || throw(ArgumentError("$w: P^$kk on H^$n has image degree above D = $D"))
      k, want, unstable = Int(kk), n + 2kk * (p - 1), 2kk > n
    else
      throw(ArgumentError("$w: $(repr(op)) is not an operation at p = $p"))
    end
    m == want ||
      throw(ArgumentError("$w: $(_opname(op, k)) on H^$n has image degree $want, not $m (D = $D)"))
    m <= D || throw(ArgumentError("$w: $(_opname(op, k)) on H^$n has image degree $m > D = $D"))
    key = (String(op), k, Int(n))
    haskey(ops, key) && throw(ArgumentError("$w: a second slot for $(_opname(op, k)) on H^$n"))
    image[key] = m
    if isequal(st, "computed")
      unstable && throw(ArgumentError("$w: $(_opname(op, k)) on H^$n is zero by instability, not computed"))
      ops[key] = zeros(Int, dimh(m), dimh(n))
      todo[key] = trues(dimh(n))
    elseif isequal(st, "zero_by_degree")
      unstable || throw(ArgumentError("$w: $(_opname(op, k)) on H^$n is zero_by_degree, but it is stable"))
      ops[key] = zeros(Int, dimh(m), dimh(n))
    elseif isequal(st, "not computed")
      # an unstable slot is zero_by_degree: marked "not computed", the instances that
      # need it (a Wu instance into the top degree, say) would be skipped, not compared
      unstable && throw(ArgumentError("$w: $(_opname(op, k)) on H^$n is zero by instability: its status is " *
                                      "zero_by_degree, not \"not computed\""))
      ops[key] = nothing
    else
      throw(ArgumentError("$w: status $(repr(st))"))
    end
  end
  entries = get(r, "operations", nothing)
  entries isa AbstractVector || throw(ArgumentError("the record has no operations list"))
  for (t, e) in enumerate(entries)
    w = "operations[$(t - 1)]"
    e isa AbstractDict && get(e, "a", nothing) isa AbstractDict || throw(ArgumentError("$w is not an entry"))
    op, kk, a, m, cs = (_required(e, f, w) for f in ("op", "k", "a", "image_degree", "coefficients"))
    n, i, label = (_required(a, f, "$w.a") for f in ("degree", "index", "label"))
    # as in a slot, k is null exactly for beta: the key below gives beta k = 0, so a beta
    # entry with k = 0 would otherwise be read as one with k null
    (op isa AbstractString && (op == "beta" ? kk === nothing : _int_field(kk)) && _int_field(m) &&
     _int_field(n) && _int_field(i)) ||
      throw(ArgumentError("$w: not an entry {op, k, a: {degree, index, label}, ...}"))
    key = (String(op), something(kk, 0), Int(n))
    haskey(todo, key) || throw(ArgumentError("$w: an entry for $(_opname(op, key[2])) on H^$n, which is " *
                                             "not a computed slot of the record"))
    isequal(m, image[key]) || throw(ArgumentError("$w: image_degree $(repr(m)), the slot's is $(image[key])"))
    1 <= i <= dimh(n) || throw(ArgumentError("$w: no class $i in degree $n"))
    isequal(label, labels[n + 1][i]) ||
      throw(ArgumentError("$w: class $i of degree $n is labelled $(repr(label)); its stored label is " *
                          repr(labels[n + 1][i])))
    todo[key][i] || throw(ArgumentError("$w: a second entry for $(_opname(op, key[2])) of $label"))
    (cs isa AbstractVector && length(cs) == dimh(m) && all(x -> x isa AbstractString, cs)) ||
      throw(ArgumentError("$w: coefficients are not $(dimh(m)) residue strings"))
    ops[key][:, i] = [_named_residue(x, p, w) for x in cs]
    todo[key][i] = false
  end
  for (key, left) in todo
    any(left) && throw(ArgumentError("the record has no entry for $(_opname(key[1], key[2])) of " *
                                     "$(labels[key[3] + 1][findfirst(left)]), in a computed slot"))
  end
  return ops
end

# The classes of degrees 0..D that the record stores under `key` (`wu` or
# `stiefel_whitney`), as [{degree, coefficients}] with one residue mod 2 per
# stored class: their coordinates, checked for shape.
function _record_classes(r::AbstractDict, key::String, D::Int, h::Vector{Int})
  x = get(r, key, nothing)
  (x isa AbstractVector && length(x) == D + 1) ||
    throw(ArgumentError("manifold.closed is true but $key is not a list for degrees 0..$D"))
  return map(0:D) do d
    e = x[d + 1]
    (e isa AbstractDict && isequal(get(e, "degree", nothing), d) &&
     get(e, "coefficients", nothing) isa AbstractVector && length(e["coefficients"]) == h[d + 1] &&
     all(s -> s isa AbstractString, e["coefficients"])) ||
      throw(ArgumentError("$key[$d] is not {degree: $d, coefficients: $(h[d + 1]) residues}"))
    Int[_named_residue(s, 2, "$key[$d]") for s in e["coefficients"]]
  end
end

# manifold.closed and, when it is true, the Wu classes v_0..v_D (`wu`) and the
# Stiefel–Whitney classes w_0..w_D (`stiefel_whitney`), p = 2. A record said
# closed must have the cohomology of a closed F_2-homology manifold, whose top
# group is F_2 (its coordinate is <z, [K]>) and whose dimensions satisfy
# Poincaré duality (so that every instance of wu_definition is substantive);
# one not closed has both classes "not_applicable". Otherwise it is refused.
function _record_manifold(r::AbstractDict, D::Int, h::Vector{Int})
  mf = get(r, "manifold", nothing)
  (mf isa AbstractDict && get(mf, "closed", nothing) isa Bool) ||
    throw(ArgumentError("a record at p = 2 needs manifold.closed (true or false)"))
  if !mf["closed"]
    for key in ("wu", "stiefel_whitney")
      isequal(get(r, key, nothing), "not_applicable") ||
        throw(ArgumentError("manifold.closed is false but $key is not \"not_applicable\""))
    end
    return false, Vector{Int}[], Vector{Int}[]
  end
  h[D + 1] == 1 || throw(ArgumentError("manifold.closed is true but H^$D has $(h[D + 1]) classes, not 1"))
  bad = findfirst(k -> h[k + 1] != h[D - k + 1], 0:D)
  isnothing(bad) ||
    throw(ArgumentError("manifold.closed is true but dim H^$(bad - 1) = $(h[bad]) and dim H^$(D - bad + 1) = " *
                        "$(h[D - bad + 2]) differ, against Poincaré duality"))
  return true, _record_classes(r, "wu", D, h), _record_classes(r, "stiefel_whitney", D, h)
end

### -------------------------------------------------------------------------
### The checks at p = 2
### -------------------------------------------------------------------------

function _check_sq_top(c::_CheckContext)
  t = _CheckTally()
  for n in 1:(c.D ÷ 2), i in 1:_dimh(c, n)
    M = _op(c, "Sq", n, n)
    isnothing(M) && (_skipped!(t); continue)
    lhs, rhs = M[:, i], _basis_product(c, n, i, n, i)
    x = _lab(c, n, i)
    _instance!(t, _dimh(c, 2n) > 0, lhs == rhs,
               () -> "Sq^$n $x = $lhs (the record) but $x·$x = $rhs, in the stored basis of H^$(2n)")
  end
  return _check_result("sq_top_equals_square", t)
end

function _check_sq1_bockstein(c::_CheckContext)
  t = _CheckTally()
  for n in 1:(c.D - 1)
    _dimh(c, n) == 0 && continue
    M = _op(c, "Sq", 1, n)
    isnothing(M) && (_skipped!(t, _dimh(c, n)); continue)
    B = bockstein_matrix(c.S, n)                  # the integral lift, at p = 2
    for i in 1:_dimh(c, n)
      lhs, rhs = M[:, i], B[:, i]
      x = _lab(c, n, i)
      _instance!(t, _dimh(c, n + 1) > 0, lhs == rhs,
                 () -> "Sq^1 $x = $lhs (the record) but beta $x = $rhs (the integral lift), in the " *
                       "stored basis of H^$(n + 1)")
    end
  end
  return _check_result("sq1_equals_bockstein", t)
end

# rank(op : H^n -> H^(n+1)) = #{invariant factors f of H_n(K; Z) with v_p(f) = 1},
# op is Sq^1 (p = 2), for 1 <= n <= D - 1, or beta (odd p), for 0 <= n <= D - 1.
function _check_rank(c::_CheckContext, H::HomologyRecord, name::String)
  t = _CheckTally()
  opn = c.p == 2 ? "Sq^1" : "beta"
  for n in (c.p == 2 ? 1 : 0):(c.D - 1)
    M = c.p == 2 ? _op(c, "Sq", 1, n) : _op(c, "beta", 0, n)
    isnothing(M) && (_skipped!(t); continue)
    r, e = _w_rank_mod(M, c.p), expected_bockstein_rank(H, n, c.p)
    _instance!(t, _dimh(c, n) > 0 && _dimh(c, n + 1) > 0, r == e,
               () -> "rank $opn : H^$n -> H^$(n + 1) is $r (the record) but H_$n(K; Z) has $e invariant " *
                     "factor(s) f with v_$(c.p)(f) = 1 (its invariant factors: " *
                     "[$(join(H.invariant_factors[n + 1], ", "))])")
  end
  return _check_result(name, t)
end

# op op x = 0 for x in H^n, n >= 1, n + 2 <= D; op is Sq^1 (p = 2) or beta (odd p).
function _check_square_zero(c::_CheckContext, name::String)
  t = _CheckTally()
  opn = c.p == 2 ? "Sq^1" : "beta"
  get_op(n) = c.p == 2 ? _op(c, "Sq", 1, n) : _op(c, "beta", 0, n)
  for n in 1:(c.D - 2), i in 1:_dimh(c, n)
    A, B = get_op(n), get_op(n + 1)
    (isnothing(A) || isnothing(B)) && (_skipped!(t); continue)
    v = _apply(c, B, A[:, i])
    x = _lab(c, n, i)
    _instance!(t, _dimh(c, n + 1) > 0 && _dimh(c, n + 2) > 0, all(iszero, v),
               () -> "$opn $opn $x = $v, not 0, in the stored basis of H^$(n + 2) ($opn $x = $(A[:, i]))")
  end
  return _check_result(name, t)
end

function _check_adem_sq1_sq2(c::_CheckContext)
  t = _CheckTally()
  for n in 0:(c.D - 3), i in 1:_dimh(c, n)
    A, B, C = _op(c, "Sq", 2, n), _op(c, "Sq", 1, n + 2), _op(c, "Sq", 3, n)
    any(isnothing, (A, B, C)) && (_skipped!(t); continue)
    lhs, rhs = _apply(c, B, A[:, i]), C[:, i]
    live = _dimh(c, n + 3) > 0 && ((n >= 2 && _dimh(c, n + 2) > 0) || n >= 3)
    x = _lab(c, n, i)
    _instance!(t, live, lhs == rhs,
               () -> "Sq^1 Sq^2 $x = $lhs but Sq^3 $x = $rhs, in the stored basis of H^$(n + 3)")
  end
  return _check_result("adem_sq1_sq2", t)
end

function _check_adem_sq2_sq2(c::_CheckContext)
  t = _CheckTally()
  for n in 0:(c.D - 4), i in 1:_dimh(c, n)
    A, B = _op(c, "Sq", 2, n), _op(c, "Sq", 2, n + 2)
    C, E = _op(c, "Sq", 1, n), _op(c, "Sq", 3, n + 1)
    any(isnothing, (A, B, C, E)) && (_skipped!(t); continue)
    lhs, rhs = _apply(c, B, A[:, i]), _apply(c, E, C[:, i])
    live = _dimh(c, n + 4) > 0 && n >= 2 && (_dimh(c, n + 2) > 0 || _dimh(c, n + 1) > 0)
    x = _lab(c, n, i)
    _instance!(t, live, lhs == rhs,
               () -> "Sq^2 Sq^2 $x = $lhs but Sq^3 Sq^1 $x = $rhs, in the stored basis of H^$(n + 4)")
  end
  return _check_result("adem_sq2_sq2", t)
end

function _check_cartan(c::_CheckContext)
  t = _CheckTally()
  D = c.D
  for a in 1:D, i in 1:_dimh(c, a), b in 1:D, j in 1:_dimh(c, b), k in 1:min(a + b, D - a - b)
    Sk = _op(c, "Sq", k, a + b)
    terms = [(s, k - s) for s in max(0, k - b):min(a, k)]
    mats = [(_op(c, "Sq", s, a), _op(c, "Sq", u, b)) for (s, u) in terms]
    (isnothing(Sk) || any(m -> isnothing(m[1]) || isnothing(m[2]), mats)) && (_skipped!(t); continue)
    xy = _basis_product(c, a, i, b, j)
    lhs = _apply(c, Sk, xy)
    rhs = zeros(Int, _dimh(c, a + b + k))
    for ((s, u), (Ms, Mu)) in zip(terms, mats)
      rhs .+= _product(c, a + s, Ms[:, i], b + u, Mu[:, j])
    end
    rhs = mod.(rhs, 2)
    # x = y, k odd, x·x = 0: Sq^k 0 = 0, and the terms (i, j) and (j, i) cancel, whatever Sq is
    live = _dimh(c, a + b + k) > 0 &&
           (_dimh(c, a + b) > 0 || any(((s, u),) -> _dimh(c, a + s) > 0 && _dimh(c, b + u) > 0, terms)) &&
           !((a, i) == (b, j) && isodd(k) && all(iszero, xy))
    x, y = _lab(c, a, i), _lab(c, b, j)
    _instance!(t, live, lhs == rhs,
               () -> "Sq^$k($x·$y) = $lhs but the sum over i + j = $k of Sq^i $x · Sq^j $y is $rhs, in " *
                     "the stored basis of H^$(a + b + k)")
  end
  return _check_result("cartan", t)
end

function _check_sw_top(c::_CheckContext, closed::Bool, w::Vector{Vector{Int}})
  name = "sw_top_equals_euler_char"
  closed || return _precondition_fails(name, "manifold.closed is false")
  c.D >= 1 || return _precondition_fails(name, "the dimension is 0 (n = D >= 1 is required)")
  _dimh(c, c.D) == 1 ||
    throw(ArgumentError("manifold.closed is true but H^$(c.D) has $(_dimh(c, c.D)) classes, not 1"))
  χ = sum((-1)^d * _dimh(c, d) for d in 0:c.D)
  wn = only(w[c.D + 1])
  t = _CheckTally()
  _instance!(t, true, wn == mod(χ, 2),
             () -> "w_$(c.D) = $wn (the record) but chi(K) = $χ (from the stored basis sizes), " *
                   "so chi mod 2 = $(mod(χ, 2))")
  return _check_result(name, t)
end

function _check_w1(c::_CheckContext, closed::Bool, w::Vector{Vector{Int}}, H::HomologyRecord)
  name = "w1_zero_iff_orientable"
  closed || return _precondition_fails(name, "manifold.closed is false")
  c.D >= 1 || return _precondition_fails(name, "the dimension is 0 (n = D >= 1 is required)")
  _dimh(c, 1) > 0 || return _precondition_fails(name, "H^1 = 0, so w_1 = 0 is forced")
  w1zero, top = all(iszero, w[2]), H.groups[c.D + 1]
  t = _CheckTally()
  _instance!(t, true, w1zero == (top == "Z"),
             () -> "w_1 = $(w[2]) is $(w1zero ? "zero" : "non-zero") (the record) but the homology " *
                   "record's H_$(c.D)(K; Z) is \"$top\"")
  return _check_result(name, t)
end

# <v_k·y, [K]> = <Sq^k y, [K]> for 0 <= k <= D and y in H^(D-k): <z, [K]> is the
# one coordinate of z in H^D = F_2 (_record_manifold has checked that H^D is
# F_2), v_k the record's wu, Sq^k y the record's (Sq^0 = id; a zero_by_degree
# slot, 2k > D, gives 0), the product from the product source.
function _check_wu_definition(c::_CheckContext, closed::Bool, v::Vector{Vector{Int}})
  name = "wu_definition"
  closed || return _precondition_fails(name, "manifold.closed is false")
  t = _CheckTally()
  D = c.D
  for k in 0:D
    n = D - k
    _dimh(c, n) == 0 && continue
    M = _op(c, "Sq", k, n)
    isnothing(M) && (_skipped!(t, _dimh(c, n)); continue)
    for j in 1:_dimh(c, n)
      lhs = only(_product(c, k, v[k + 1], n, _unit(c, n, j)))
      rhs = only(M[:, j])
      y = _lab(c, n, j)
      _instance!(t, _dimh(c, k) > 0 && _dimh(c, n) > 0, lhs == rhs,
                 () -> "<v_$k·$y, [K]> = $lhs (v_$k = $(v[k + 1]), the record's wu) but <Sq^$k $y, [K]> = " *
                       "$rhs (the record's operations), the coordinate in H^$D = F_2")
    end
  end
  return _check_result(name, t)
end

# w_m = Σ_{i+j=m, 0<=j<=i} Sq^j v_i for 0 <= m <= D: w and v the record's
# stiefel_whitney and wu, Sq^j the record's (Sq^0 = id).
function _check_sw_equals_sq_of_wu(c::_CheckContext, closed::Bool, v::Vector{Vector{Int}},
                                   w::Vector{Vector{Int}})
  name = "sw_equals_sq_of_wu"
  closed || return _precondition_fails(name, "manifold.closed is false")
  t = _CheckTally()
  for m in 0:c.D
    terms = [(i, m - i) for i in cld(m, 2):m]               # i + j = m, 0 <= j <= i
    mats = [_op(c, "Sq", j, i) for (i, j) in terms]
    any(isnothing, mats) && (_skipped!(t); continue)
    rhs = zeros(Int, _dimh(c, m))
    for ((i, _), M) in zip(terms, mats)
      rhs .+= _apply(c, M, v[i + 1])
    end
    rhs = mod.(rhs, 2)
    _instance!(t, _dimh(c, m) > 0, w[m + 1] == rhs,
               () -> "w_$m = $(w[m + 1]) (the record's stiefel_whitney) but the sum over i + j = $m, " *
                     "j <= i, of Sq^j v_i is $rhs (the record's wu and operations), in the stored basis " *
                     "of H^$m")
  end
  return _check_result(name, t)
end

### -------------------------------------------------------------------------
### The checks at odd p
### -------------------------------------------------------------------------

function _check_beta_derivation(c::_CheckContext)
  t = _CheckTally()
  D = c.D
  for a in 1:D, i in 1:_dimh(c, a), b in 1:(D - a - 1), j in 1:_dimh(c, b)
    Bab, Ba, Bb = _op(c, "beta", 0, a + b), _op(c, "beta", 0, a), _op(c, "beta", 0, b)
    any(isnothing, (Bab, Ba, Bb)) && (_skipped!(t); continue)
    lhs = _apply(c, Bab, _basis_product(c, a, i, b, j))
    rhs = mod.(_product(c, a + 1, Ba[:, i], b, _unit(c, b, j)) .+
               (isodd(a) ? -1 : 1) .* _product(c, a, _unit(c, a, i), b + 1, Bb[:, j]), c.p)
    # x = y of odd degree: x·x = 0, and beta(x)·x = x·beta(x) cancels, whatever beta is
    live = _dimh(c, a + b + 1) > 0 && (_dimh(c, a + b) > 0 || _dimh(c, a + 1) > 0 || _dimh(c, b + 1) > 0) &&
           !((a, i) == (b, j) && isodd(a))
    x, y = _lab(c, a, i), _lab(c, b, j)
    _instance!(t, live, lhs == rhs,
               () -> "beta($x·$y) = $lhs but beta($x)·$y + (-1)^$a $x·beta($y) = $rhs, in the stored " *
                     "basis of H^$(a + b + 1)")
  end
  return _check_result("beta_derivation", t)
end

function _check_p_top(c::_CheckContext)
  t = _CheckTally()
  p, k = c.p, 1
  while 2k * p <= c.D
    n = 2k
    for i in 1:_dimh(c, n)
      M = _op(c, "P", k, n)
      isnothing(M) && (_skipped!(t); continue)
      e = _unit(c, n, i)
      y, d = e, n                                   # x^p = x·(x·(⋯·x)), p factors
      for _ in 2:p
        y = _product(c, n, e, d, y)
        d += n
      end
      lhs = M[:, i]
      x = _lab(c, n, i)
      _instance!(t, _dimh(c, 2k * p) > 0, lhs == y,
                 () -> "P^$k $x = $lhs (the record) but $x^$p = $y, in the stored basis of H^$(2k * p)")
    end
    k += 1
  end
  return _check_result("p_top_equals_power", t)
end

function _check_cartan_p1(c::_CheckContext)
  t = _CheckTally()
  D, q = c.D, 2 * (c.p - 1)
  for a in 1:D, i in 1:_dimh(c, a), b in 1:(D - a - q), j in 1:_dimh(c, b)
    Pab, Pa, Pb = _op(c, "P", 1, a + b), _op(c, "P", 1, a), _op(c, "P", 1, b)
    any(isnothing, (Pab, Pa, Pb)) && (_skipped!(t); continue)
    lhs = _apply(c, Pab, _basis_product(c, a, i, b, j))
    rhs = mod.(_product(c, a + q, Pa[:, i], b, _unit(c, b, j)) .+
               _product(c, a, _unit(c, a, i), b + q, Pb[:, j]), c.p)
    # x = y of odd degree: x·x = 0, and P^1 x·x = -x·P^1 x cancels, whatever P^1 is
    live = _dimh(c, a + b + q) > 0 &&
           (_dimh(c, a + b) > 0 || (a >= 2 && _dimh(c, a + q) > 0) || (b >= 2 && _dimh(c, b + q) > 0)) &&
           !((a, i) == (b, j) && isodd(a))
    x, y = _lab(c, a, i), _lab(c, b, j)
    _instance!(t, live, lhs == rhs,
               () -> "P^1($x·$y) = $lhs but P^1($x)·$y + $x·P^1($y) = $rhs, in the stored basis of " *
                     "H^$(a + b + q)")
  end
  return _check_result("cartan_p1", t)
end

### -------------------------------------------------------------------------
### Entry points
### -------------------------------------------------------------------------

"""
    steenrod_check_details(record, S, rec, H) -> Vector{RecordCheck}

Evaluate the record checks of the Steenrod record `record` (the `Dict` that
[`steenrod_record`](@ref) builds, or a parsed record) of the (space, p) whose
gate-verified stored cohomology is `S` and ring record `rec`, with `H` the
integral homology record of the same complex. Returns one [`RecordCheck`](@ref)
per check of `steenrod_check_names(p)`, in that order. Pure: nothing is
written, and `record` is only read.

The operations are read from `record["slots"]` and `record["operations"]`
(and, at p = 2, `manifold.closed`, `wu` and `stiefel_whitney`); products from
the ring record's `structure_constants` when complete, else from `cup` on `S`;
the invariant factors and the top group from `H`. See the header of checks.jl
for every check, its instances and the status rules.

Throws an `ArgumentError` when the inputs do not belong together (`record` not
over F_p with p = S.p, `rec` not of S's complex and labels, `H` not over Z or of
another complex or space), or when `record` does not have a shape the checks can
read (a slot or an entry missing, repeated, misplaced or malformed; a slot whose
status is not `zero_by_degree` exactly when it is unstable; at p = 2,
`manifold.closed` not a Bool, `wu` or `stiefel_whitney` not "not_applicable"
on a record not closed, nor lists of residues for the degrees 0..D on one
closed, or a record said closed whose H^D is not F_2 or whose dimensions do not
satisfy Poincaré duality).
"""
function steenrod_check_details(record::AbstractDict, S::StoredCohomology, rec::RingRecord, H::HomologyRecord)
  r = record isa JSON3.Object ? _plain_json(record) : record
  p, D = S.p, dimension(S.K)
  (isequal(get(r, "coefficients", nothing), "F_$p") && rec.coefficients == "F_$p") ||
    throw(ArgumentError("the record is over $(repr(get(r, "coefficients", nothing))), the ring record over " *
                        "$(repr(rec.coefficients)) and the cohomology over F_$p"))
  rr = get(r, "ring_record", nothing)
  (rr isa AbstractDict && isequal(get(rr, "sha256", nothing), rec.sha256)) ||
    throw(ArgumentError("the record's ring_record.sha256 is not the SHA-256 $(rec.sha256) of the ring record given"))
  (rec.dimension == D && length(rec.labels) == D + 1 && rec.labels == S.labels) ||
    throw(ArgumentError("the ring record is not that of the stored cohomology given (dimension or labels differ)"))
  (H.coefficients == "Z" && H.dimension == D && H.facets_sha256 == rec.facets_sha256 && H.space == rec.space) ||
    throw(ArgumentError("the homology record ($(H.coefficients), dimension $(H.dimension), space " *
                        "$(repr(H.space))) is not the integral homology of the ring record's complex"))
  h = [n_classes(S, d) for d in 0:D]
  ops = _record_operations(r, p, D, h, rec.labels)
  stored = rec.structure_constants_complete ? stored_products(S, rec) : nothing
  c = _CheckContext(p, D, h, rec.labels, ops, S, stored, Dict{_ProductKey,Vector{Int}}())
  out = if p == 2
    closed, v, w = _record_manifold(r, D, h)
    [_check_sq_top(c), _check_sq1_bockstein(c), _check_rank(c, H, "sq1_rank_matches_torsion"),
     _check_square_zero(c, "adem_sq1_sq1"), _check_adem_sq1_sq2(c), _check_adem_sq2_sq2(c),
     _check_cartan(c), _check_sw_top(c, closed, w), _check_w1(c, closed, w, H),
     _check_wu_definition(c, closed, v), _check_sw_equals_sq_of_wu(c, closed, v, w)]
  else
    [_check_rank(c, H, "beta_rank_matches_torsion"), _check_square_zero(c, "beta_beta_zero"),
     _check_beta_derivation(c), _check_p_top(c), _check_cartan_p1(c)]
  end
  Tuple(x.name for x in out) == steenrod_check_names(p) ||
    error("internal error: the checks evaluated are not steenrod_check_names($p)")
  return out
end

"""
    steenrod_checks(record, S, rec, H) -> Dict{String,Any}

The record's `checks` field: name => status (`"pass"`, `"fail"` or
`"not_applicable"`) for each check of [`steenrod_check_details`](@ref), which
it calls (and whose errors it throws).
"""
steenrod_checks(record::AbstractDict, S::StoredCohomology, rec::RingRecord, H::HomologyRecord) =
  Dict{String,Any}(c.name => c.status for c in steenrod_check_details(record, S, rec, H))
