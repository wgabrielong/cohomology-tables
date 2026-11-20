#!/usr/bin/env julia
#=
The two Steenrod columns of records/MANIFEST.tsv, written from the Steenrod
records: the FpKernel writer.

    julia --project=FpKernel scripts/steenrod_manifest.jl                  # write them
    julia --project=FpKernel scripts/steenrod_manifest.jl --check          # compare, write nothing
    julia --project=FpKernel scripts/steenrod_manifest.jl --records DIR [--check]

It runs in the FpKernel environment, with the standard library and FpKernel
only (no OSCAR, no main package). DIR (`--records`, default the repository's
records/) holds MANIFEST.tsv, the Steenrod records and the ring records. For
each row of DIR/MANIFEST.tsv the script reads the five records
DIR/<record_stem(space)>.F<p>.steenrod.json, p in {2, 3, 5, 7, 11}, and the
ring record that each one binds, DIR/<record_stem(space)>.F<p>.json, for the
dimensions of the cohomology groups. It derives two values from them. Both are
basis-independent invariants, in the same spirit as the f_vector and
integral_homology columns.

steenrod_ranks: the ranks of the non-zero operations, over all five primes.
  Items <p>:<op>(<n>)=<r>, separated by single spaces, where <op> is Sq^k
  (p = 2), beta or P^k (odd p), n is the source degree, and r is the rank over
  F_p of the operation's matrix H^n -> H^m, read from the record's
  `operations` and reduced with FpKernel's echelon bases mod p. The items come
  in ascending p, then in the record's slot order. Only slots with status
  `computed` and r > 0 are listed; the value is `none` when there are none.

stiefel_whitney: from the p = 2 record. `-` when manifold.closed is false;
  otherwise `1` when w_i = 0 for every i >= 1; otherwise the degrees i >= 1
  with w_i != 0 (a non-zero coefficient in the record's stiefel_whitney entry of
  degree i), as `w1 w2 ...`, separated by single spaces.

Rows of records/MANIFEST.tsv as this script writes them (steenrod_ranks, then
stiefel_whitney):

    RP^2       2:Sq^1(1)=1                            w1 w2
    RP^4       2:Sq^1(1)=1 2:Sq^1(3)=1 2:Sq^2(2)=1    w1 w4
    CP^2       2:Sq^2(2)=1                            w2 w4
    CP^3       2:Sq^2(2)=1 3:P^1(2)=1                 1
    HP^2       2:Sq^4(4)=1 3:P^1(4)=1                 w4 w8
    L(3,1)     3:beta(1)=1                            1
    K3         none                                   1
    M(Z/3,1)   3:beta(1)=1                            -     (a Moore space, not a manifold)
    point      none                                   1
    S^0        none                                   -     (not connected, so not closed)

The rows. MANIFEST.tsv has one row per space with ring records (198 in the
release). The six heavy spaces have only `not computed` Steenrod stubs and no
row; the script adds no row and removes none.

Writing. Each column replaces its values in place when the header already has
it, and is appended otherwise, at the end of the header and of every row, in
the order steenrod_ranks, stiefel_whitney. Every other byte of the file is
preserved: the other columns, the row order, each line's ending (LF, or CRLF:
a CR right before the LF is part of the ending), and the final newline, or
its absence. A line that is empty or white space only is not a row and is kept
as it is. The file is written only when its bytes change, by
FpKernel._write_atomic: a temporary .MANIFEST.tsv.tmp beside it, then
mv(tmp, path; force = true). On Julia 1.12.7, with which the release was made,
that mv first tries rename(2), which replaces the file atomically: a reader sees
the old file or the new one, never a partial one. Julia documents mv with
force = true as removing the target first. The Tests workflow also runs this
script's tests on Julia 1.10 and on the latest release, but they check the
bytes written, not that the replacement is atomic. The script writes nothing
else.

It refuses, with exit status 1 and nothing written, when:
  * any row lacks one of its five records;
  * a record's `space` differs from the row's;
  * a record is not computed: its `status` is not "computed" (a heavy space's
    `not computed` stub, or a `partially computed` record, whose missing slots
    the column could not show);
  * any record has a check `fail`;
  * the MANIFEST's header is missing the column `space`.
It also refuses input it cannot read as such: no DIR/MANIFEST.tsv, or an
empty one; a header naming space, steenrod_ranks or stiefel_whitney more than
once; a row whose number of tab-separated fields differs from the header's; a
record that does not parse as a JSON object, whose `coefficients` are not F_<p>
of its file name, or whose `checks` are not exactly the record checks for its p
(FpKernel's steenrod_check_names), each pass, fail or not_applicable; and a
record that does not have the shape its ring record gives it. So no slot,
entry or class can go missing from a rank unnoticed:
  * the ring record: `ring_record` is {file: <stem>.F<p>.json, sha256}; that
    file is in DIR and FpKernel's read_ring_record reads it; its SHA-256 is
    `ring_record.sha256`; and its space, its coefficients and its `complex`
    block are the Steenrod record's. dim H^d is the number of classes it
    stores in degree d, and D is the dimension of its complex;
  * the slots are the ledger of D and p (docs/STEENROD.md, "slots"), in any
    order. That is every (op, k, n) with image degree at most D (Sq^k, k >= 1,
    at p = 2; beta, and P^k with k >= 1, at odd p), once each, with that image
    degree. A slot's status is zero_by_degree exactly when it is unstable
    (k > n for Sq^k, 2k > n for P^k), and computed otherwise;
  * the entries: every entry belongs to a computed slot, and a computed slot
    on H^n has exactly one entry for each class 1..dim H^n, with the slot's
    image degree m and dim H^m residues mod p as coefficients;
  * manifold and stiefel_whitney (p = 2): stiefel_whitney is "not_applicable"
    exactly when manifold.closed is false. Otherwise it lists the degrees
    0..D in order, degree d with dim H^d residues mod 2.
Every row is examined before it refuses, and the refusal lists every problem
found.

--check writes nothing. It exits 0 when both columns are present and every row
holds what the script would write, and 1 otherwise: it lists each differing row
(the space, then each column's present value, or "absent", and the value it
would write), or prints the refusal.

Exit status: 0 when the columns were written, were already up to date, or
--check passes; 1 for a refusal, a write that failed, or a --check that does
not pass; 2 for a usage error.

FpKernel's tests include this file to call its functions in-process
(`space_values`, `render_manifest`, `main`, ...); they define
FPKERNEL_MANIFEST_INCLUDED in the including module first.
=#

using FpKernel

const REPO = normpath(joinpath(@__DIR__, ".."))
"The two columns this script writes, in the order it appends them."
const STEENROD_COLUMNS = ("steenrod_ranks", "stiefel_whitney")
"The primes of the Steenrod records, in the order steenrod_ranks lists them."
const MANIFEST_PRIMES = (2, 3, 5, 7, 11)
const USAGE = "usage: julia --project=FpKernel scripts/steenrod_manifest.jl [--records <dir>] [--check]"

"The inputs are not a release whose columns the script can write: it writes nothing."
struct Refusal <: Exception
  msg::String
end
Base.showerror(io::IO, e::Refusal) = print(io, e.msg)

struct UsageError <: Exception
  msg::String
end
Base.showerror(io::IO, e::UsageError) = print(io, e.msg)

### -------------------------------------------------------------------------
### One record: its items of steenrod_ranks, and stiefel_whitney
### -------------------------------------------------------------------------

_int(x) = x isa Integer && !(x isa Bool)

# A malformed record: an ArgumentError, which `space_values` turns into a
# Refusal naming the file.
_bad(msg::AbstractString) = throw(ArgumentError(msg))

# JSON3's objects and arrays as plain Dicts and Vectors.
_plain(x::FpKernel.JSON3.Object) = Dict{String,Any}(String(k) => _plain(v) for (k, v) in x)
_plain(x::FpKernel.JSON3.Array) = Any[_plain(v) for v in x]
_plain(x) = x

# The key (op, k, n) of a slot or an entry, beta with k = 0, after checking that
# it names an operation at p: Sq^k with k >= 1 at p = 2; beta (k null) or P^k with
# k >= 1 at odd p; n >= 0.
function _op_key(op, k, n, p::Int, w::AbstractString)
  (_int(n) && n >= 0) || _bad("$w: degree $(repr(n)) is not an integer >= 0")
  if p == 2
    (isequal(op, "Sq") && _int(k) && k >= 1) || _bad("$w: $(repr(op)) with k = $(repr(k)) is not an operation at p = 2")
    return ("Sq", Int(k), Int(n))
  elseif isequal(op, "beta")
    k === nothing || _bad("$w: beta has k = $(repr(k)), not null")
    return ("beta", 0, Int(n))
  elseif isequal(op, "P")
    (_int(k) && k >= 1) || _bad("$w: P with k = $(repr(k)) is not an operation")
    return ("P", Int(k), Int(n))
  end
  _bad("$w: $(repr(op)) is not an operation at p = $p")
end

# The degree of op^k's image on H^n.
_image_degree(op::String, k::Int, n::Int, p::Int) = op == "Sq" ? n + k : op == "beta" ? n + 1 : n + 2k * (p - 1)

_opname(op::String, k::Int) = op == "beta" ? "beta" : "$op^$k"

# Zero by instability, so a zero_by_degree slot: Sq^k on H^n with k > n, P^k on
# H^n with 2k > n; beta never is.
_unstable(op::String, k::Int, n::Int) = op == "Sq" ? k > n : op == "P" ? 2k > n : false

"""
    slot_ledger(D, p) -> Vector{Tuple{String,Int,Int}}

The slots of a Steenrod record over F_p of a complex of dimension D
(docs/STEENROD.md, "slots"), as keys (op, k, n) with beta's k = 0: every operation
at p whose image degree is at most D. At p = 2 that is Sq^k on H^n for k >= 1;
at odd p, beta on H^n, and P^k on H^n for k >= 1.
"""
function slot_ledger(D::Int, p::Int)
  ledger = Tuple{String,Int,Int}[]
  if p == 2
    for k in 1:D, n in 0:(D - k)
      push!(ledger, ("Sq", k, n))
    end
  else
    for n in 0:(D - 1)
      push!(ledger, ("beta", 0, n))
    end
    for k in 1:fld(D, 2 * (p - 1)), n in 0:(D - 2k * (p - 1))
      push!(ledger, ("P", k, n))
    end
  end
  return ledger
end

"""
    record_dims(dir, record, stem, p) -> Vector{Int}

dim H^d(K; F_p) for d = 0..D (entry d + 1), as stored by the ring record that the
parsed Steenrod record `record` binds: the number of its classes in degree d,
read by FpKernel's `read_ring_record`. That ring record must be
dir/<stem>.F<p>.json, which `record["ring_record"]` names with its SHA-256, and
have the record's space, coefficients F_p and `complex` block. Throws an
`ArgumentError` otherwise.
"""
function record_dims(dir::AbstractString, r::AbstractDict, stem::AbstractString, p::Int)
  path = ring_record_path(dir, stem, p)
  file = basename(path)
  b = get(r, "ring_record", nothing)
  (b isa AbstractDict && isequal(get(b, "file", nothing), file) && get(b, "sha256", nothing) isa AbstractString) ||
    _bad("ring_record is $(repr(b)), not {\"file\": \"$file\", \"sha256\": <its SHA-256>}")
  isfile(path) || _bad("its ring record $file is not in $dir")
  rec = try
    read_ring_record(path)
  catch err
    err isa InterruptException && rethrow()
    _bad("its ring record $file cannot be read: " * first(sprint(showerror, err), 200))
  end
  rec.sha256 == b["sha256"] ||
    _bad("its ring record $file has the SHA-256 $(rec.sha256), not ring_record.sha256 = $(b["sha256"])")
  isequal(rec.space, get(r, "space", nothing)) || _bad("its ring record $file is the record of the space $(repr(rec.space))")
  rec.coefficients == "F_$p" || _bad("its ring record $file has coefficients $(repr(rec.coefficients)), not \"F_$p\"")
  isequal(_plain(rec.raw[:complex]), get(r, "complex", nothing)) || _bad("its complex block is not its ring record's")
  rec.dimension >= 0 || _bad("its ring record $file has the dimension $(rec.dimension)")
  return [length(labels) for labels in rec.labels]
end

"""
    rank_mod(columns, m, p) -> Int

The rank over F_p of the matrix whose columns are `columns`, each a vector of
`m` integers: the columns are reduced into an `Echelon(m, p)` (FpKernel's
linear algebra), and the rank is the number of vectors it holds.
"""
function rank_mod(columns::AbstractVector{<:AbstractVector{<:Integer}}, m::Integer, p::Integer)
  E = Echelon(m, p)
  for c in columns
    length(c) == m || throw(ArgumentError("a column of length $(length(c)) in a matrix with $m rows"))
    v = reduce_vec(E, sparse_from_dense(c, p))
    iszero(v) || add_reduced!(E, v)
  end
  return FpKernel.rank(E)
end

"""
    record_ranks(record, p, dims) -> Vector{String}

The items of steenrod_ranks that the Steenrod record `record` (a parsed record
over F_p) contributes: `"<p>:<op>(<n>)=<r>"` for each slot with status
`computed` whose matrix has rank r > 0 over F_p, in the record's slot order.
The matrix of a slot is read from `operations`: one column per source class, its
`coefficients` (residues mod p, the coordinates in the stored basis of the
target). `dims[d + 1]` is dim H^d for d = 0..D, from the ring record the record
binds (`record_dims`). Throws an `ArgumentError` when the slots and entries do
not have the shape those dimensions give the record (see the header).
"""
function record_ranks(r::AbstractDict, p::Int, dims::AbstractVector{<:Integer})
  D = length(dims) - 1
  slots, entries = get(r, "slots", nothing), get(r, "operations", nothing)
  slots isa AbstractVector || _bad("the record has no slots list")
  entries isa AbstractVector || _bad("the record has no operations list")
  order = Tuple{String,Int,Int}[]                               # the slots, in the record's order
  columns = Dict{Tuple{String,Int,Int},Dict{Int,Vector{Int}}}()  # computed slot => index => column
  for (t, s) in enumerate(slots)
    w = "slots[$(t - 1)]"
    s isa AbstractDict || _bad("$w is not an object")
    key = _op_key(get(s, "op", nothing), get(s, "k", nothing), get(s, "degree", nothing), p, w)
    op, k, n = key
    key in order && _bad("$w: a second slot for $(_opname(op, k)) on H^$n")
    m = _image_degree(op, k, n, p)
    m <= D || _bad("$w: $(_opname(op, k)) on H^$n has the image degree $m > D = $D, so it is not a slot")
    isequal(get(s, "image_degree", nothing), m) ||
      _bad("$w: $(_opname(op, k)) on H^$n has image_degree $(repr(get(s, "image_degree", nothing))), not $m")
    push!(order, key)
    st = get(s, "status", nothing)
    (isequal(st, "computed") || isequal(st, "zero_by_degree")) ||
      _bad("$w: status $(repr(st)), in a record whose status is computed")
    want = _unstable(op, k, n) ? "zero_by_degree" : "computed"
    st == want || _bad("$w: $(_opname(op, k)) on H^$n is $(want == "computed" ? "stable" : "unstable"), " *
                       "so its status is $want, not $(repr(st))")
    st == "computed" && (columns[key] = Dict{Int,Vector{Int}}())
  end
  lacking = setdiff(slot_ledger(D, p), order)
  isempty(lacking) || _bad("the slots lack $(join(["$(_opname(op, k)) on H^$n" for (op, k, n) in lacking], ", ")), " *
                           "which a record of dimension $D over F_$p has")
  for (t, e) in enumerate(entries)
    w = "operations[$(t - 1)]"
    (e isa AbstractDict && get(e, "a", nothing) isa AbstractDict) || _bad("$w is not an entry")
    a = e["a"]
    key = _op_key(get(e, "op", nothing), get(e, "k", nothing), get(a, "degree", nothing), p, w)
    op, k, n = key
    haskey(columns, key) || _bad("$w: an entry for $(_opname(op, k)) on H^$n, which is not a computed slot")
    m = _image_degree(op, k, n, p)
    isequal(get(e, "image_degree", nothing), m) ||
      _bad("$w: an entry for $(_opname(op, k)) on H^$n with image_degree $(repr(get(e, "image_degree", nothing))), not $m")
    i = get(a, "index", nothing)
    (_int(i) && 1 <= i <= dims[n + 1]) ||
      _bad("$w: index $(repr(i)) is not a class of H^$n (dim H^$n = $(dims[n + 1]) in the ring record)")
    haskey(columns[key], i) && _bad("$w: a second entry for class $i of $(_opname(op, k)) on H^$n")
    cs = get(e, "coefficients", nothing)
    (cs isa AbstractVector && all(x -> x isa AbstractString, cs)) || _bad("$w: coefficients are not residue strings")
    length(cs) == dims[m + 1] ||
      _bad("$w: $(length(cs)) coefficients, but dim H^$m = $(dims[m + 1]) in the ring record")
    columns[key][i] = [parse_residue(x, p) for x in cs]
  end
  items = String[]
  for key in order
    haskey(columns, key) || continue                      # zero_by_degree
    op, k, n = key
    cols = columns[key]
    lack = setdiff(1:dims[n + 1], keys(cols))
    isempty(lack) || _bad("the slot of $(_opname(op, k)) on H^$n has no entry for class$(length(lack) == 1 ? "" : "es") " *
                          "$(join(lack, ", ")) (dim H^$n = $(dims[n + 1]) in the ring record)")
    isempty(cols) && continue                             # H^n = 0
    r = rank_mod([cols[i] for i in 1:dims[n + 1]], dims[_image_degree(op, k, n, p) + 1], p)
    r > 0 && push!(items, "$p:$(_opname(op, k))($n)=$r")
  end
  return items
end

"""
    record_stiefel_whitney(record, dims) -> String

The stiefel_whitney value of a parsed p = 2 Steenrod record: `"-"` when
`manifold.closed` is false; otherwise `"1"` when the record's w_i is 0 for every
i >= 1, and else the degrees i >= 1 with w_i != 0, as `"w1 w2 ..."`. `dims` is as
for `record_ranks`. Throws an `ArgumentError` when manifold and stiefel_whitney
do not have the record's shape.
"""
function record_stiefel_whitney(r::AbstractDict, dims::AbstractVector{<:Integer})
  mf = get(r, "manifold", nothing)
  (mf isa AbstractDict && get(mf, "closed", nothing) isa Bool) || _bad("the record has no manifold.closed (true or false)")
  sw = get(r, "stiefel_whitney", nothing)
  if !mf["closed"]
    isequal(sw, "not_applicable") || _bad("manifold.closed is false but stiefel_whitney is not \"not_applicable\"")
    return "-"
  end
  D = length(dims) - 1
  (sw isa AbstractVector && length(sw) == D + 1) ||
    _bad("manifold.closed is true but stiefel_whitney is not a list for degrees 0..$D")
  degrees = String[]
  for d in 0:D
    e = sw[d + 1]
    (e isa AbstractDict && _int(get(e, "degree", nothing)) && e["degree"] == d &&
     get(e, "coefficients", nothing) isa AbstractVector && all(x -> x isa AbstractString, e["coefficients"])) ||
      _bad("stiefel_whitney[$d] is not {degree: $d, coefficients: residue strings}")
    length(e["coefficients"]) == dims[d + 1] ||
      _bad("stiefel_whitney[$d] has $(length(e["coefficients"])) coefficients, but dim H^$d = $(dims[d + 1]) " *
           "in the ring record")
    nonzero = any(x -> parse_residue(x, 2) != 0, e["coefficients"])
    d >= 1 && nonzero && push!(degrees, "w$d")
  end
  return isempty(degrees) ? "1" : join(degrees, " ")
end

### -------------------------------------------------------------------------
### One row: its five records and its two values
### -------------------------------------------------------------------------

"""
    read_steenrod_record(path, space, p) -> Dict

The Steenrod record at `path` (over F_p, for the MANIFEST row of `space`),
parsed, after the refusals that concern a record as a whole: it exists, parses
as a JSON object, names `space`, has status `computed` and coefficients F_p, and
its `checks` are exactly the record checks for p, none of them `fail`. Throws a
`Refusal` naming the file otherwise.
"""
function read_steenrod_record(path::AbstractString, space::AbstractString, p::Int)
  f = basename(path)
  isfile(path) || throw(Refusal("no record $f"))
  r = try
    _plain(FpKernel.JSON3.read(read(path, String)))
  catch err
    err isa InterruptException && rethrow()
    throw(Refusal("$f does not parse: " * first(sprint(showerror, err), 200)))
  end
  r isa AbstractDict || throw(Refusal("$f is not a JSON object"))
  sp = get(r, "space", nothing)
  isequal(sp, space) || throw(Refusal("$f is the record of the space $(repr(sp)), not of $(repr(space))"))
  st = get(r, "status", nothing)
  isequal(st, "computed") || throw(Refusal("$f is not computed: its status is $(repr(st))"))
  cf = get(r, "coefficients", nothing)
  isequal(cf, "F_$p") || throw(Refusal("$f has coefficients $(repr(cf)), not \"F_$p\""))
  c = get(r, "checks", nothing)
  names = sort!(collect(String, steenrod_check_names(p)))
  (c isa AbstractDict && sort!(collect(String, keys(c))) == names &&
   all(v -> v in ("pass", "fail", "not_applicable"), values(c))) ||
    throw(Refusal("$f: its checks are not the $(length(names)) record checks for p = $p, each pass, fail or " *
                  "not_applicable: $(repr(c))"))
  failed = sort!([String(k) for (k, v) in c if v == "fail"])
  isempty(failed) || throw(Refusal("$f has a check that fails: $(join(failed, ", "))"))
  return r
end

"""
    space_values(dir, space) -> (steenrod_ranks, stiefel_whitney)

The two values of the MANIFEST row of `space`, derived from its five Steenrod
records `dir/<record_stem(space)>.F<p>.steenrod.json`, each read against the
ring record it binds. Throws a `Refusal` naming the file for every refusal that
concerns a record.
"""
function space_values(dir::AbstractString, space::AbstractString)
  stem = record_stem(space)
  items, sw = String[], ""
  for p in MANIFEST_PRIMES
    path = steenrod_record_path(dir, stem, p)
    r = read_steenrod_record(path, space, p)
    try
      dims = record_dims(dir, r, stem, p)
      append!(items, record_ranks(r, p, dims))
      p == 2 && (sw = record_stiefel_whitney(r, dims))
    catch err
      err isa ArgumentError || rethrow()
      throw(Refusal("$(basename(path)) cannot be read: $(err.msg)"))
    end
  end
  return (isempty(items) ? "none" : join(items, " "), sw)
end

### -------------------------------------------------------------------------
### The file
### -------------------------------------------------------------------------

"""
    manifest_lines(text) -> Vector{Tuple{String,String}}

`text` cut into lines, each `(content, ending)`: the ending is "\\n", "\\r\\n",
or "" for a last line without one, and the content is the line without it.
Concatenating `content * ending` over the lines gives back `text`, byte for
byte (nothing is decoded: the cuts are made on the bytes).
"""
function manifest_lines(text::AbstractString)
  b = codeunits(String(text))
  n = length(b)
  lines = Tuple{String,String}[]
  i = 1
  while i <= n
    j = findnext(==(UInt8('\n')), b, i)
    if isnothing(j)
      push!(lines, (String(b[i:n]), ""))
      break
    end
    crlf = j > i && b[j - 1] == UInt8('\r')
    push!(lines, (String(b[i:(crlf ? j - 2 : j - 1)]), crlf ? "\r\n" : "\n"))
    i = j + 1
  end
  return lines
end

# The position of the column `name` in the header, or `nothing`; a name the header
# has twice is refused.
function _column(header, name::String, path::AbstractString)
  at = findall(==(name), header)
  length(at) > 1 && throw(Refusal("the header of $path names the column $name $(length(at)) times"))
  return isempty(at) ? nothing : only(at)
end

"""
    render_manifest(dir) -> NamedTuple

Everything the script would do to `dir/MANIFEST.tsv`, without writing anything:
`path`; `old` and `new`, the file's text now and with the two columns written;
`appended`, the columns its header lacks (appended in this order); `rows`, the
number of rows; `differing`, one line per row whose values change, naming the
space and each column's present value (or "absent") and new value. Throws a
`Refusal` listing every problem when the script refuses.
"""
function render_manifest(dir::AbstractString)
  path = joinpath(dir, "MANIFEST.tsv")
  isfile(path) || throw(Refusal("there is no MANIFEST.tsv in $dir"))
  old = read(path, String)
  lines = manifest_lines(old)
  isempty(lines) && throw(Refusal("$path is empty: it has no header"))
  header = split(first(lines[1]), '\t')
  ispace = _column(header, "space", path)
  isnothing(ispace) && throw(Refusal("the header of $path has no column space"))
  at = [_column(header, c, path) for c in STEENROD_COLUMNS]
  appended = String[c for (c, i) in zip(STEENROD_COLUMNS, at) if isnothing(i)]
  out = IOBuffer()
  print(out, join(vcat(header, appended), '\t'), last(lines[1]))
  problems, differing, rows = String[], String[], 0
  for (ln, (content, ending)) in enumerate(lines)
    ln == 1 && continue
    if isempty(strip(content))                            # not a row: kept as it is
      print(out, content, ending)
      continue
    end
    rows += 1
    cells = split(content, '\t')
    if length(cells) != length(header)
      push!(problems, "line $ln has $(length(cells)) fields, the header has $(length(header))")
      continue
    end
    space = String(cells[ispace])
    vals = try
      space_values(dir, space)
    catch err
      err isa Refusal || rethrow()
      push!(problems, "line $ln, space $(repr(space)): $(err.msg)")
      continue
    end
    # a column the header has is replaced in place; the others are appended, in
    # STEENROD_COLUMNS order, as in the header
    new_cells = collect(AbstractString, cells)
    change = String[]
    for (j, c) in enumerate(STEENROD_COLUMNS)
      now = isnothing(at[j]) ? nothing : String(cells[at[j]])
      isnothing(at[j]) ? push!(new_cells, vals[j]) : (new_cells[at[j]] = vals[j])
      isequal(now, vals[j]) ||
        push!(change, "$c $(isnothing(now) ? "absent" : repr(now)), would be $(repr(vals[j]))")
    end
    isempty(change) || push!(differing, "$space: $(join(change, "; "))")
    print(out, join(new_cells, '\t'), ending)
  end
  isempty(problems) ||
    throw(Refusal("$(length(problems)) problem$(length(problems) == 1 ? "" : "s") in $path:\n  " *
                  join(problems, "\n  ")))
  return (path = path, old = old, new = String(take!(out)), appended = appended, rows = rows,
          differing = differing)
end

### -------------------------------------------------------------------------
### The command
### -------------------------------------------------------------------------

function parse_args(args::Vector{String})
  records, check = nothing, false
  i = 1
  while i <= length(args)
    a = args[i]
    if a == "--check"
      check = true
    elseif a == "--records"
      i < length(args) || throw(UsageError("--records needs a directory"))
      isnothing(records) || throw(UsageError("--records is given twice"))
      records = args[i + 1]
      i += 1
    else
      throw(UsageError("unknown argument $(repr(a))"))
    end
    i += 1
  end
  return (records = something(records, joinpath(REPO, "records")), check = check)
end

function main(args::Vector{String})
  cfg = try
    parse_args(args)
  catch err
    err isa UsageError || rethrow()
    println(stderr, "error: ", err.msg, "\n", USAGE)
    return 2
  end
  r = try
    render_manifest(cfg.records)
  catch err
    err isa Refusal || rethrow()
    println(stderr, "steenrod_manifest: refused, nothing written: ", err.msg)
    return 1
  end
  cols = join(STEENROD_COLUMNS, " and ")
  if cfg.check
    if r.new == r.old
      println("steenrod_manifest --check: the columns $cols of $(r.path) hold what this script writes ",
              "($(r.rows) rows)")
      return 0
    end
    println(stderr, "steenrod_manifest --check: the columns $cols of $(r.path) are not what this script ",
            "writes", isempty(r.appended) ? "" : " (the header lacks $(join(r.appended, " and ")))",
            "; $(length(r.differing)) of $(r.rows) rows differ:")
    foreach(d -> println(stderr, "  ", d), r.differing)
    return 1
  end
  if r.new == r.old
    println("steenrod_manifest: $(r.path) already holds the columns $cols as this script writes them ",
            "($(r.rows) rows); nothing written")
    return 0
  end
  try
    FpKernel._write_atomic(r.path, r.new)
  catch err
    (err isa SystemError || err isa Base.IOError) || rethrow()
    println(stderr, "steenrod_manifest: could not write $(r.path): ", sprint(showerror, err))
    return 1
  end
  println("steenrod_manifest: wrote the columns $cols of $(r.path): $(r.rows) rows, ",
          "$(length(r.differing)) changed",
          isempty(r.appended) ? "" : "; appended the column$(length(r.appended) == 1 ? "" : "s") " *
                                     join(r.appended, " and "))
  return 0
end

# Run as a script, always. FpKernel's tests include this file to call its
# functions in-process; they define FPKERNEL_MANIFEST_INCLUDED in the including
# module first, and nothing else turns `main` off.
isdefined(@__MODULE__, :FPKERNEL_MANIFEST_INCLUDED) || exit(main(ARGS))
