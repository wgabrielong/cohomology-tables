#=
Reading the ring and homology records, and writing JSON the way they are written.

The readers turn a record into typed fields and refuse anything outside the
shape `src/records.jl` writes: a missing key, a coefficient that is not a
residue, a face that is not a sorted vertex list. They do not decide whether the
record is *right*; that is the gate's job (gate.jl).

The writer is not new code. `_json`, `_json_string`, `json_string`,
`record_prefix` and `_write_atomic` below are copied verbatim from
src/records.jl (the docstrings and comments with them), so that Steenrod records
come out byte-for-byte in the ring records' style: keys sorted, two-space
indentation for objects, arrays inline, a trailing newline. FpKernel cannot
depend on the main package (that would pull in OSCAR and defeat the point of an
independent check), so the copy is deliberate; the tests pin its output.
=#

"Schema identifier of the ring records this package reads."
const RING_RECORD_SCHEMA = "cohomology-tables/ring-record/1"

"Schema identifier of the homology records this package reads."
const HOMOLOGY_RECORD_SCHEMA = "cohomology-tables/homology-record/1"

"""
    sha256_hex(bytes_or_string) -> String

Lowercase hex SHA-256 of the given bytes (a `String` is hashed as its UTF-8
bytes, as `facets_sha256` is).
"""
sha256_hex(x::Union{AbstractVector{UInt8},AbstractString}) = bytes2hex(SHA.sha256(x))

"""
    file_sha256(path) -> String

Lowercase hex SHA-256 of a file's bytes.
"""
file_sha256(path::AbstractString) = bytes2hex(open(SHA.sha256, path))

"""
    ClassRef(degree, index, label)

One basis class as `structure_constants` names it: degree, 1-based index within
that degree, and label.
"""
struct ClassRef
  degree::Int
  index::Int
  label::String
end

"""
    StructureConstant

One entry of a ring record's `structure_constants`: the product of the classes
`a` and `b` has coordinates `coefficients` (strings, as stored) in degree
`product_degree`.
"""
struct StructureConstant
  a::ClassRef
  b::ClassRef
  product_degree::Int
  coefficients::Vector{String}
end

"""
    RingRecord

A ring record (`records/<stem>.<coeff>.json`), parsed. Fields:

* `path`, `sha256`   -- where it was read from and the SHA-256 of its bytes
                        (a Steenrod record binds its basis to these bytes)
* `space`, `topological_type`, `coefficients` (`"F_2"`, `"Z"`, ...)
* `dimension`, `n_vertices`, `n_facets`, `f_vector`, `facets_sha256`,
  `canonicalization` -- from `complex` (the gate pins `canonicalization`'s
                        text, and the key set of `complex`)
* `vertex_order_convention` (required; the gate also pins its text)
* `labels[d+1]`, `invariant_factors[d+1]` -- per degree, as stored
* `representatives[d+1][i]` -- the stored cocycle of class i in degree d, as a
                        vector of `(face, coefficient)` with `face` the 0-based
                        sorted vertex list and `coefficient` the stored string
* `structure_constants`, `structure_constants_complete`
* `raw`               -- the whole parsed JSON object, for fields not listed here
"""
struct RingRecord
  path::String
  sha256::String
  space::String
  topological_type::String
  coefficients::String
  dimension::Int
  n_vertices::Int
  n_facets::Int
  f_vector::Vector{Int}
  facets_sha256::String
  canonicalization::String
  vertex_order_convention::String
  labels::Vector{Vector{String}}
  invariant_factors::Vector{Vector{String}}
  representatives::Vector{Vector{Vector{Tuple{Vector{Int},String}}}}
  structure_constants::Vector{StructureConstant}
  structure_constants_complete::Bool
  raw::JSON3.Object
end

Base.show(io::IO, r::RingRecord) =
  print(io, "RingRecord(", repr(r.space), ", ", r.coefficients, ", dim ", r.dimension, ")")

function _field(obj, key::AbstractString, what::AbstractString)
  obj isa AbstractDict || throw(ArgumentError("$what is not a JSON object"))
  haskey(obj, Symbol(key)) || throw(ArgumentError("$what has no \"$key\""))
  return obj[Symbol(key)]
end

# The message of an exception without its type prefix, for wrapping it in
# another ArgumentError (so a report never reads "ArgumentError: ... ArgumentError:").
_message(err) = err isa ArgumentError ? err.msg : sprint(showerror, err)

# `parse_residue(s, p)`, with `what` (the field being read: a string, or a
# function returning one, so a hot loop builds it only on failure) prefixed to
# the message of a bad residue. Ctrl-C is never turned into a bad residue.
function _named_residue(s, p::Integer, what)
  try
    return parse_residue(s, p)
  catch err
    err isa InterruptException && rethrow()
    throw(ArgumentError("$(what isa AbstractString ? what : what()): " * _message(err)))
  end
end

function _string(x, what::AbstractString)
  x isa AbstractString || throw(ArgumentError("$what is not a string: $(repr(x))"))
  return String(x)
end

function _int(x, what::AbstractString)
  (x isa Integer && !(x isa Bool)) || throw(ArgumentError("$what is not an integer: $(repr(x))"))
  return Int(x)
end

function _bool(x, what::AbstractString)
  x isa Bool || throw(ArgumentError("$what is not a boolean: $(repr(x))"))
  return x
end

function _array(x, what::AbstractString)
  x isa AbstractVector || throw(ArgumentError("$what is not an array"))
  return x
end

# The writer writes every key once. JSON3 keeps every occurrence of a repeated
# key (and reads the last), so a record repeating a key anywhere carries bytes
# no check reads, under a SHA-256 that a Steenrod record would bind: refused.
function _refuse_repeated_keys(x, where::AbstractString)
  if x isa JSON3.Object
    seen = Set{Symbol}()
    for k in keys(x)
      k in seen && throw(ArgumentError("$where repeats the key \"$k\"; the writer writes each key once"))
      push!(seen, k)
    end
    for (k, v) in pairs(x)
      _refuse_repeated_keys(v, "$where.$k")
    end
  elseif x isa JSON3.Array
    for (i, v) in enumerate(x)
      _refuse_repeated_keys(v, "$where[$(i - 1)]")
    end
  end
  return nothing
end

function _class_ref(x, what::AbstractString)
  return ClassRef(_int(_field(x, "degree", what), "$what.degree"),
                  _int(_field(x, "index", what), "$what.index"),
                  _string(_field(x, "label", what), "$what.label"))
end

"""
    read_ring_record(path) -> RingRecord

Read and parse a ring record. Throws an `ArgumentError` naming the field if the
file does not have the shape src/records.jl writes (schema, `space`,
`topological_type` and `coefficients` strings, the `complex` block with
`n_facets` and a `canonicalization` string, a `vertex_order_convention` string,
one `cohomology` entry per degree `0:dimension` with as many labels as
representatives, faces as strictly increasing non-negative integers,
coefficients as strings, well-formed `structure_constants`). JSON and file
errors propagate as thrown.
"""
function read_ring_record(path::AbstractString)
  bytes = read(path)
  obj = JSON3.read(bytes)
  obj isa JSON3.Object || throw(ArgumentError("$path: top level is not a JSON object"))
  what = basename(path)
  _refuse_repeated_keys(obj, what)
  schema = _string(_field(obj, "schema", what), "$what schema")
  schema == RING_RECORD_SCHEMA ||
    throw(ArgumentError("$what: schema \"$schema\", expected \"$RING_RECORD_SCHEMA\""))
  cx = _field(obj, "complex", what)
  D = _int(_field(cx, "dimension", "$what complex"), "$what complex.dimension")
  fv = [_int(x, "$what complex.f_vector") for x in _array(_field(cx, "f_vector", "$what complex"), "$what complex.f_vector")]
  coh = _array(_field(obj, "cohomology", what), "$what cohomology")
  length(coh) == D + 1 ||
    throw(ArgumentError("$what: $(length(coh)) cohomology entries for dimension $D"))
  labels = Vector{Vector{String}}(undef, D + 1)
  invf = Vector{Vector{String}}(undef, D + 1)
  reps = Vector{Vector{Vector{Tuple{Vector{Int},String}}}}(undef, D + 1)
  for d in 0:D
    w = "$what cohomology[$d]"
    blk = coh[d + 1]
    _int(_field(blk, "degree", w), "$w.degree") == d ||
      throw(ArgumentError("$w: degree field is $(blk[:degree]), expected $d"))
    labels[d + 1] = [_string(x, "$w.basis_labels") for x in _array(_field(blk, "basis_labels", w), "$w.basis_labels")]
    invf[d + 1] = [_string(x, "$w.invariant_factors") for x in _array(_field(blk, "invariant_factors", w), "$w.invariant_factors")]
    cr = _array(_field(blk, "cocycle_representatives", w), "$w.cocycle_representatives")
    length(cr) == length(labels[d + 1]) ||
      throw(ArgumentError("$w: $(length(cr)) representatives for $(length(labels[d + 1])) labels"))
    reps[d + 1] = map(enumerate(cr)) do (i, terms)
      map(_array(terms, "$w representative $i")) do t
        f = [_int(v, "$w representative $i face") for v in _array(_field(t, "face", "$w representative $i term"), "$w representative $i face")]
        length(f) == d + 1 ||
          throw(ArgumentError("$w representative $i: face $f has $(length(f)) vertices, expected $(d + 1)"))
        all(>=(0), f) && all(k -> f[k] < f[k + 1], 1:(length(f) - 1)) ||
          throw(ArgumentError("$w representative $i: face $f is not a strictly increasing list of 0-based labels"))
        (f, _string(_field(t, "coefficient", "$w representative $i term"), "$w representative $i coefficient"))
      end
    end
  end
  sc = map(enumerate(_array(_field(obj, "structure_constants", what), "$what structure_constants"))) do (k, e)
    w = "$what structure_constants[$k]"
    StructureConstant(_class_ref(_field(e, "a", w), "$w.a"), _class_ref(_field(e, "b", w), "$w.b"),
                      _int(_field(e, "product_degree", w), "$w.product_degree"),
                      [_string(x, "$w.coefficients") for x in _array(_field(e, "coefficients", w), "$w.coefficients")])
  end
  return RingRecord(String(path), bytes2hex(SHA.sha256(bytes)),
                    _string(_field(obj, "space", what), "$what space"),
                    _string(_field(obj, "topological_type", what), "$what topological_type"),
                    _string(_field(obj, "coefficients", what), "$what coefficients"),
                    D, _int(_field(cx, "n_vertices", "$what complex"), "$what complex.n_vertices"),
                    _int(_field(cx, "n_facets", "$what complex"), "$what complex.n_facets"), fv,
                    _string(_field(cx, "facets_sha256", "$what complex"), "$what complex.facets_sha256"),
                    _string(_field(cx, "canonicalization", "$what complex"), "$what complex.canonicalization"),
                    _string(_field(obj, "vertex_order_convention", what), "$what vertex_order_convention"),
                    labels, invf, reps, StructureConstant[sc...],
                    _bool(_field(obj, "structure_constants_complete", what), "$what structure_constants_complete"),
                    obj)
end

"""
    coefficient_prime(coefficients) -> Int

The prime `p` of a coefficient symbol `"F_p"` (as in a record's `coefficients`
field); an `ArgumentError` for anything else (`"Z"`, `"Q"`, a non-prime, a `p`
above [`MAX_PRIME`](@ref), refused before it is tested for primality).
"""
function coefficient_prime(c::AbstractString)
  m = match(r"^F_([0-9]+)$", c)
  isnothing(m) && throw(ArgumentError("coefficients \"$c\" are not F_p"))
  p = tryparse(Int, m.captures[1])              # nothing beyond typemax(Int)
  !isnothing(p) && p <= MAX_PRIME ||
    throw(ArgumentError("coefficients \"$c\": the prime exceeds MAX_PRIME = $MAX_PRIME"))
  is_prime(p) || throw(ArgumentError("coefficients \"$c\": $p is not a prime"))
  return p
end
coefficient_prime(r::RingRecord) = coefficient_prime(r.coefficients)

"""
    parse_residue(s, p) -> Int

A stored coefficient over F_p: the decimal string of an integer in `0:p-1`
(the form src/records.jl writes). Anything else throws an `ArgumentError`.
"""
function parse_residue(s::AbstractString, p::Integer)
  ok = !isempty(s) && all(c -> '0' <= c <= '9', s) && (length(s) == 1 || s[1] != '0')
  x = ok ? tryparse(Int, s) : nothing
  (isnothing(x) || x >= p) &&
    throw(ArgumentError("\"$s\" is not a residue in 0:$(p - 1)"))
  return x
end

"""
    representative_cochains(rec, K, p) -> Vector{Vector{SparseVec}}

The stored representatives of `rec` as cochains on `K` over F_p:
`out[d+1][i]` is class i of degree d. Throws an `ArgumentError` naming the class
if a face is not a face of `K`, appears twice in one representative, or has a
coefficient that is not a residue mod p. Zero coefficients are dropped.
"""
function representative_cochains(rec::RingRecord, K::SimplicialComplex, p::Integer)
  D = rec.dimension
  D == dimension(K) ||
    throw(ArgumentError("record dimension $D, complex dimension $(dimension(K))"))
  out = Vector{Vector{SparseVec}}(undef, D + 1)
  for d in 0:D
    out[d + 1] = map(enumerate(rec.representatives[d + 1])) do (i, terms)
      w = "degree $d class $i ($(rec.labels[d + 1][i]))"
      idx, val = Int[], Int[]
      for (f, c) in terms
        j = face_index(K, d, f)
        j == 0 && throw(ArgumentError("$w: [$(join(f, ", "))] is not a face of the complex"))
        x = _named_residue(c, p, () -> "$w, face [$(join(f, ", "))]")
        push!(idx, j)
        push!(val, x)
      end
      length(unique(idx)) == length(idx) ||
        throw(ArgumentError("$w: a face appears more than once"))
      sparse_mod(idx, val, p)
    end
  end
  return out
end

"""
    HomologyRecord

A homology record (`records/<stem>.homology.<coeff>.json`), parsed: per degree
the `group` symbol, `invariant_factors` (strings; `"0"` is a free summand),
`torsion` (strings) and `rank`, plus `space`, `coefficients`, `dimension`,
`facets_sha256`, `path`, and the `raw` JSON object.
"""
struct HomologyRecord
  path::String
  space::String
  coefficients::String
  dimension::Int
  facets_sha256::String
  groups::Vector{String}
  invariant_factors::Vector{Vector{String}}
  torsion::Vector{Vector{String}}
  ranks::Vector{Int}
  raw::JSON3.Object
end

Base.show(io::IO, r::HomologyRecord) =
  print(io, "HomologyRecord(", repr(r.space), ", ", r.coefficients, ", ", r.groups, ")")

"""
    read_homology_record(path) -> HomologyRecord

Read and parse a homology record; throws an `ArgumentError` if it does not have
the shape src/records.jl writes.
"""
function read_homology_record(path::AbstractString)
  obj = JSON3.read(read(path))
  obj isa JSON3.Object || throw(ArgumentError("$path: top level is not a JSON object"))
  what = basename(path)
  schema = _string(_field(obj, "schema", what), "$what schema")
  schema == HOMOLOGY_RECORD_SCHEMA ||
    throw(ArgumentError("$what: schema \"$schema\", expected \"$HOMOLOGY_RECORD_SCHEMA\""))
  cx = _field(obj, "complex", what)
  D = _int(_field(cx, "dimension", "$what complex"), "$what complex.dimension")
  hs = _array(_field(obj, "homology", what), "$what homology")
  length(hs) == D + 1 ||
    throw(ArgumentError("$what: $(length(hs)) homology entries for dimension $D"))
  groups, invf, tors, ranks = String[], Vector{String}[], Vector{String}[], Int[]
  for d in 0:D
    w = "$what homology[$d]"
    h = hs[d + 1]
    _int(_field(h, "degree", w), "$w.degree") == d ||
      throw(ArgumentError("$w: degree field is $(h[:degree]), expected $d"))
    push!(groups, _string(_field(h, "group", w), "$w.group"))
    push!(invf, [_string(x, "$w.invariant_factors") for x in _array(_field(h, "invariant_factors", w), "$w.invariant_factors")])
    push!(tors, [_string(x, "$w.torsion") for x in _array(_field(h, "torsion", w), "$w.torsion")])
    push!(ranks, _int(_field(h, "rank", w), "$w.rank"))
  end
  return HomologyRecord(String(path), _string(_field(obj, "space", what), "$what space"),
                        _string(_field(obj, "coefficients", what), "$what coefficients"), D,
                        _string(_field(cx, "facets_sha256", "$what complex"), "$what complex.facets_sha256"),
                        groups, invf, tors, ranks, obj)
end

"""
    ring_record_path(dir, stem, p) -> String

`<dir>/<stem>.F<p>.json`, the ring record of one space over F_p.
"""
ring_record_path(dir::AbstractString, stem::AbstractString, p::Integer) =
  joinpath(dir, "$(stem).F$(p).json")

"""
    homology_record_path(dir, stem, coeff) -> String

`<dir>/<stem>.homology.<coeff>.json`; `coeff` as in the filenames (`"Z"`,
`"Q"`, `"F2"`, ...).
"""
homology_record_path(dir::AbstractString, stem::AbstractString, coeff::AbstractString) =
  joinpath(dir, "$(stem).homology.$(coeff).json")

# From here to the end of `json_string`: copied verbatim from src/records.jl
# (at commit cfed2bc). Do not edit one copy without the other; the tests pin the
# output byte for byte.

### -------------------------------------------------------------------------
### A very small JSON writer
### -------------------------------------------------------------------------
#
# Hand-rolled so that the package does not gain a dependency purely to emit a
# few hundred flat records. Only the types used below are supported.

# Every method takes `indent` (most ignore it) so that keyword dispatch from the
# container methods reaches the scalar ones; without it they fall through to the
# stringifying fallback and integers come out quoted.
_json(io::IO, ::Nothing; indent::Int = 0) = print(io, "null")
_json(io::IO, x::Bool; indent::Int = 0) = print(io, x ? "true" : "false")
_json(io::IO, x::Integer; indent::Int = 0) = print(io, x)
_json(io::IO, x::AbstractString; indent::Int = 0) = _json_string(io, x)

function _json_string(io::IO, s::AbstractString)
  print(io, '"')
  for c in s
    if c == '"'
      print(io, "\\\"")
    elseif c == '\\'
      print(io, "\\\\")
    elseif c == '\n'
      print(io, "\\n")
    elseif c == '\r'
      print(io, "\\r")
    elseif c == '\t'
      print(io, "\\t")
    elseif c < ' '
      print(io, "\\u", lpad(string(UInt16(c); base = 16), 4, '0'))
    else
      print(io, c)
    end
  end
  print(io, '"')
end

function _json(io::IO, v::AbstractVector; indent::Int = 0)
  isempty(v) && return print(io, "[]")
  print(io, "[")
  for (i, x) in enumerate(v)
    i > 1 && print(io, ", ")
    _json(io, x; indent = indent)
  end
  print(io, "]")
end

function _json(io::IO, d::AbstractDict; indent::Int = 0)
  isempty(d) && return print(io, "{}")
  pad, inner = " " ^ indent, " " ^ (indent + 2)
  print(io, "{\n")
  ks = sort!(collect(keys(d)); by = String)   # deterministic key order
  for (i, k) in enumerate(ks)
    print(io, inner)
    _json_string(io, String(k))
    print(io, ": ")
    _json(io, d[k]; indent = indent + 2)
    i < length(ks) && print(io, ",")
    print(io, "\n")
  end
  print(io, pad, "}")
end

_json(io::IO, x; indent::Int = 0) = _json_string(io, string(x))

"Serialise a record to JSON text."
function json_string(d::AbstractDict)
  io = IOBuffer()
  _json(io, d; indent = 0)
  print(io, "\n")
  return String(take!(io))
end


### -------------------------------------------------------------------------
### Copied verbatim from src/records.jl: record_prefix and _write_atomic
### -------------------------------------------------------------------------

"""
    record_prefix(name) -> String

The filename prefix, up to and including the dot, shared by every record for one
space: `"<slug>_<digest>."`.

Matching records by slug alone is wrong -- `Sigma_4` is a prefix of
`Sigma_4_x_S_1` -- so the eight-hex digest of the untruncated name is part of the
prefix and makes it unambiguous.

`kind` selects a record family: `""` is the cup product ring record (so existing
filenames are unchanged) and `"homology"` gives `<slug>_<digest>.homology.<coeff>.json`.
`record_prefix(name)` with no kind still matches every record for a space.
"""
function record_prefix(name::AbstractString; kind::AbstractString = "")
  slug = strip(replace(name, r"[^A-Za-z0-9]+" => "_"), '_')
  isempty(slug) && (slug = "space")
  base = "$(slug)_$(first(bytes2hex(SHA.sha256(name)), 8))."
  return isempty(kind) ? base : "$(base)$(kind)."
end

"""
    _write_atomic(path, text) -> String

Write `text` to `path` via a temp file in the same directory, then rename. The
rename is atomic on a POSIX filesystem, so a reader never sees a half-written
record and a crash mid-write leaves the previous file intact.
"""
function _write_atomic(path::AbstractString, text::AbstractString)
  tmp = joinpath(dirname(path), ".$(basename(path)).tmp")
  try
    open(tmp, "w") do io
      print(io, text)
    end
    mv(tmp, path; force = true)
  catch
    isfile(tmp) && rm(tmp; force = true)
    rethrow()
  end
  return path
end

### -------------------------------------------------------------------------
### Record names
### -------------------------------------------------------------------------

"""
    record_stem(name) -> String

The stem shared by every record file of one space: [`record_prefix`](@ref)
without its trailing dot, `"<slug>_<first 8 hex of sha256(name)>"`. The facet
cache uses it too (`cache/canonical/<stem>.txt`).
"""
record_stem(name::AbstractString) = chop(record_prefix(name))
