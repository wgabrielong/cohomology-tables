#=
The Alexander–Whitney cup product, on cochains and on stored classes.

For an a-cochain α and a b-cochain β, on an (a+b)-face σ = [v_0 < ... < v_{a+b}]:

    (α ∪ β)(σ) = α(v_0 .. v_a) · β(v_a .. v_{a+b}),

with no sign, the vertices in the ascending order of the canonical labels. This
is the convention the ring records name in `vertex_order_convention`, and the
gate checks that it reproduces their `structure_constants`.

Rather than visiting every (a+b)-face, the product walks the supports: the
support of β is indexed by first vertex, and each face τ in the support of α is
paired with the faces ρ of β's support that start at τ's last vertex. The
concatenation τ ∪ ρ is sorted by construction, and it contributes exactly when
it is a face of K. Every σ has one front face and one back face, so each face of
the product is reached at most once.
=#

"""
    cup(K, p, a, α, b, β) -> SparseVec

The Alexander–Whitney product of the a-cochain `α` and the b-cochain `β` on `K`,
an (a+b)-cochain, over F_p (or Z when `p == 0`). Zero when `a + b > dim K`.
"""
function cup(K::SimplicialComplex, p::Integer, a::Integer, α::SparseVec,
             b::Integer, β::SparseVec)
  D = dimension(K)
  (0 <= a <= D && 0 <= b <= D) ||
    throw(ArgumentError("degrees ($a, $b) outside 0:$D"))
  n = a + b
  (n > D || iszero(α) || iszero(β)) && return SparseVec()
  Fa, Fb, In = K.faces[a + 1], K.faces[b + 1], K.index[n + 1]
  (α.idx[end] <= length(Fa) && β.idx[end] <= length(Fb)) ||
    throw(ArgumentError("cochain index outside the faces of its degree"))
  starts = Dict{Int,Vector{Int}}()          # first vertex => positions in β
  for k in eachindex(β.idx)
    push!(get!(Vector{Int}, starts, Fb[β.idx[k]][1]), k)
  end
  oi, ov = Int[], Int[]
  σ = Vector{Int}(undef, n + 1)
  for ka in eachindex(α.idx)
    τ = Fa[α.idx[ka]]
    ks = get(starts, τ[end], nothing)
    isnothing(ks) && continue
    copyto!(σ, 1, τ, 1, a + 1)
    for kb in ks
      copyto!(σ, a + 1, Fb[β.idx[kb]], 1, b + 1)   # σ[a+1] is the shared vertex
      s = get(In, σ, 0)
      s == 0 && continue
      push!(oi, s)
      push!(ov, α.val[ka] * β.val[kb])
    end
  end
  return sparse_mod(oi, ov, p)
end

"""
    cup(S::StoredCohomology, (a, i), (b, j)) -> Vector{Int}

The product of the i-th stored degree-a class and the j-th stored degree-b
class, in stored-basis coordinates of degree a+b (empty above the dimension).
Throws if the product of the representatives does not reduce (see [`coords`](@ref)).
"""
function cup(S::StoredCohomology, x::Tuple{Integer,Integer}, y::Tuple{Integer,Integer})
  (a, i), (b, j) = x, y
  1 <= i <= n_classes(S, a) || throw(ArgumentError("no class $i in degree $a"))
  1 <= j <= n_classes(S, b) || throw(ArgumentError("no class $j in degree $b"))
  a + b > dimension(S.K) && return Int[]
  z = cup(S.K, S.p, a, S.reps[a + 1][i], b, S.reps[b + 1][j])
  return coords(S, a + b, z)
end

"""
    cup(S::StoredCohomology, a, x, b, y) -> Vector{Int}

The product of the classes with stored-basis coordinates `x` (degree a) and `y`
(degree b), in stored-basis coordinates of degree a+b.
"""
function cup(S::StoredCohomology, a::Integer, x::AbstractVector{<:Integer},
             b::Integer, y::AbstractVector{<:Integer})
  a + b > dimension(S.K) && return Int[]
  z = cup(S.K, S.p, a, cochain(S, a, x), b, cochain(S, b, y))
  return coords(S, a + b, z)
end

"""
    product_table(S) -> Dict{Tuple{Tuple{Int,Int},Tuple{Int,Int}},Vector{Int}}

Every product of two stored basis classes whose degrees sum to at most the
dimension: `((a, i), (b, j)) => coordinates of z_{a,i} ∪ z_{b,j}`, zero products
included. This is what a ring record's `structure_constants` lists (minus its
zero entries) when `structure_constants_complete` is true.
"""
function product_table(S::StoredCohomology)
  D = dimension(S.K)
  out = Dict{Tuple{Tuple{Int,Int},Tuple{Int,Int}},Vector{Int}}()
  for a in 0:D, i in 1:n_classes(S, a), b in 0:(D - a), j in 1:n_classes(S, b)
    out[((a, i), (b, j))] = cup(S, (a, i), (b, j))
  end
  return out
end
