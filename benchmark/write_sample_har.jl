# Writes the GTAP Julia package's public sample data (get_sample_data(), 7 regions x 6 sectors, from the
# free GTAP 9 database) as GTAP v7 HAR files (basedata.har, default.prm, sets.har) for the fast GTAP solver.
# Element names are shortened to valid 12-character GEMPACK names (same order as the sample).
using GlobalTradeAnalysisProjectModelV7, NamedArrays
const OUTD = ARGS[1]; mkpath(OUTD)   # julia write_sample_har.jl <output folder>
(; hData, hParameters, hSets) = get_sample_data()
const RENAME = Dict("oceania"=>"oceania","asis"=>"asia","americas"=>"americas","eu"=>"eu","other europe"=>"oth_europe",
    "mena"=>"mena","sub-saharan africa"=>"ssa","crops"=>"crops","animals"=>"animals","extract"=>"extract",
    "processed food"=>"proc_food","manuf"=>"manuf","svces"=>"svces","land"=>"land","skilled labor"=>"sklab",
    "unskilled labor"=>"unsklab","capital"=>"capital","other"=>"natres")
rn(a) = [get(RENAME, string(x), string(x)) for x in a]
function renamed(x)
    x isa NamedArray || return x
    NamedArray(Array(x), Tuple(rn(n) for n in names(x)), Tuple(dimnames(x)))
end
hData = Dict(k => renamed(v) for (k, v) in hData)
hParameters = Dict(k => renamed(v) for (k, v) in hParameters)
hSets = Dict(k => rn(v) for (k, v) in hSets)
# ---- minimal HAR writer (record layout of public-cge-data/build/write_har_2022.jl, without dropping length-1 axes)
wchunk(io, p::Vector{UInt8}) = (n = Int32(length(p)); write(io, n); write(io, p); write(io, n))
const ELREN = Dict("skilled labor" => "sklab", "unskilled labor" => "unsklab")
elname(e) = get(ELREN, string(e), string(e))
pad(s, n) = (b = Vector{UInt8}(string(s)); length(b) <= n || error("too long: $s"); vcat(b, fill(UInt8(' '), n - length(b))))
i32(xs) = collect(reinterpret(UInt8, Int32.(xs)))
function w1c(io, name, desc, els)
    wchunk(io, pad(uppercase(name), 4))
    wchunk(io, vcat(pad("", 4), Vector{UInt8}("1CFULL"), pad(desc, 70), i32([2, length(els), 12])))
    wchunk(io, vcat(pad("", 4), i32([1, length(els), length(els)]), [pad(lowercase(elname(e)), 12) for e in els]...))
end
function w2i(io, name, desc, v::Int)
    wchunk(io, pad(name, 4))
    wchunk(io, vcat(pad("", 4), Vector{UInt8}("2IFULL"), pad(desc, 70), i32([2, 1, 1])))
    wchunk(io, vcat(pad("", 4), i32([1, 1, 1, 1, 1, 1, 1, v])))
end
function chunks(sizes)
    isempty(sizes) && return [Tuple{Int,Int}[]]
    length(sizes) == 1 && return [[(1, sizes[1])]]
    plane = prod(sizes[1:end-1])
    if plane <= 8000
        step = min(sizes[end], max(1, 8000 ÷ plane)); out = []; s = 1
        while s <= sizes[end]
            e = min(sizes[end], s + step - 1); push!(out, [[(1, n) for n in sizes[1:end-1]]; (s, e)]); s = e + 1
        end
        return out
    end
    [[l; (k, k)] for k in 1:sizes[end] for l in chunks(sizes[1:end-1])]
end
function span(sizes, ranges)
    off, stride, cnt = 0, 1, 1
    for (n, (a, b)) in zip(sizes, ranges); off += (a - 1) * stride; stride *= n; cnt *= b - a + 1; end
    off, cnt
end
function wre(io, name, desc, labs, sets, vals)
    vals = Array{Float64}(vals); sz = collect(size(vals))
    length(sz) == length(labs) || error("rank $name")
    for (n, l) in zip(sz, labs); length(sets[l]) == n || error("$name: $l"); end
    d7 = vcat(sz, fill(1, 7 - length(sz)))
    wchunk(io, pad(uppercase(name), 4))
    wchunk(io, vcat(pad("", 4), Vector{UInt8}("REFULL"), pad(desc, 70), i32([7]), i32(d7)))
    N = length(labs)
    nb = vcat(i32([length(unique(labs)), 1, N]), pad(uppercase(name), 12), i32([1]))
    for l in labs; append!(nb, pad(uppercase(l), 12)); end
    append!(nb, fill(UInt8('k'), N)); append!(nb, zeros(UInt8, 4 * (1 + N)))
    wchunk(io, vcat(pad("", 4), nb))
    seen = Set{String}()
    for l in labs
        l in seen && continue; push!(seen, l)
        els = [pad(lowercase(elname(e)), 12) for e in sets[l]]
        wchunk(io, vcat(pad("", 4), i32([1, length(els), length(els)]), els...))
    end
    flat = Float32.(vec(vals)); cs = chunks(sz); nc = length(cs)
    wchunk(io, vcat(pad("", 4), i32([2 * nc + 1, 7, d7...])))
    for (i, r) in enumerate(cs)
        rem = nc - i + 1; meta = fill(Int32(1), 15); meta[1] = 2 * rem; meta[2] = 1; meta[3] = sz[1]
        p = 4
        for d in 2:length(sz); meta[p] = r[d][1]; meta[p+1] = r[d][2]; p += 2; end
        off, cnt = span(sz, r)
        wchunk(io, vcat(pad("", 4), collect(reinterpret(UInt8, meta))))
        nbytes = Int32(8 + 4 * cnt)
        write(io, nbytes); write(io, pad("", 4)); write(io, Int32(2 * rem - 1)); write(io, flat[off+1:off+cnt]); write(io, nbytes)
    end
end

# ---- sets
S(k) = string.(collect(hSets[k]))
reg, comm, acts, marg, endw = S("reg"), S("comm"), S("acts"), S("marg"), S("endw")
println("sets: reg=", reg, " comm=", length(comm), " acts=", length(acts), " marg=", marg, " endw=", endw)
println("hSets keys: ", sort(collect(keys(hSets))))
println("hData keys: ", sort(collect(keys(hData))))
println("hParameters keys: ", sort(collect(keys(hParameters))))
eflg = hParameters["eflg"]; endt = string.(names(eflg, 2))
println("EFLG: ", eflg)
endm = [e for e in endw if eflg[e, "mobile"] == 1]; ends = [e for e in endw if eflg[e, "sluggish"] == 1]; endf = [e for e in endw if eflg[e, "fixed"] == 1]
SETS = Dict("REG" => reg, "COMM" => comm, "ACTS" => acts, "MARG" => marg, "ENDW" => endw, "ENDT" => endt)
open(joinpath(OUTD, "sets.har"), "w") do io
    w1c(io, "REG", "Set REG regions", reg); w1c(io, "COMM", "Set COMM traded commodities", comm)
    w1c(io, "MARG", "Set MARG margin commodities", marg); w1c(io, "ACTS", "Set ACTS activities", acts)
    w1c(io, "ENDW", "Set ENDW endowments", endw); w1c(io, "ENDM", "Set ENDWM mobile endowments", endm)
    isempty(endf) || w1c(io, "ENDF", "Set ENDWF sector-specific endowments", endf)
    isempty(ends) || w1c(io, "ENDS", "Set ENDWS sluggish endowments", ends)
    w1c(io, "ENDT", "Set ENDWT endowment types", endt)
end
# dimension labels of each header, from the NamedArray's own axes (mapped to set names)
function labs_of(x)
    out = String[]
    for ax in names(x)
        a = string.(ax)
        l = a == reg ? "REG" : a == comm ? "COMM" : a == acts ? "ACTS" : a == marg ? "MARG" : a == endw ? "ENDW" : a == endt ? "ENDT" : error("unknown axis $a")
        push!(out, l)
    end
    out
end
function writeall(path, D, ks; extra = io -> nothing)
    open(path, "w") do io
        wre(io, "DVER", "version of GTAP data", ["ONE"], Dict("ONE" => ["1"]), [7.0])
        for k in ks
            haskey(D, k) || (println("  missing ", k); continue)
            x = D[k]
            if k == "rdlt"
                w2i(io, "RDLT", "RORDELTA switch", Int(round(x isa Number ? x : only(vec(Array(x)))))); continue
            end
            if k == "esbs"
                wre(io, "ESBS", "esbs", ["MARG"], SETS, fill(Float64(x isa Number ? x : only(vec(Array(x)))), length(marg))); continue
            end
            if x isa Number || ndims(x) == 0
                wre(io, uppercase(k), k, ["ONE"], Dict("ONE" => ["1"]), [Float64(only(vec(fill(x))))])
                continue
            end
            L = labs_of(x)
            # ESBS: one value per margin commodity in GTAP 11; keep as is
            wre(io, uppercase(k), k, L, SETS, Array(x))
        end
        extra(io)
    end
end
DATK = ["evfb", "evfp", "evos", "vdfb", "vdfp", "vmfb", "vmfp", "vdpb", "vdpp", "vmpb", "vmpp", "vdgb", "vdgp", "vmgb", "vmgp",
    "vdib", "vdip", "vmib", "vmip", "vxsb", "vfob", "vcif", "vmsb", "vst", "vtwr", "save", "vdep", "vkb", "pop", "maks", "makb"]
writeall(joinpath(OUTD, "basedata.har"), hData, DATK; extra = io -> wre(io, "DPSM", "sum of distribution parameters", ["REG"], SETS, ones(length(reg))))
PARK = ["esbt", "esbc", "esbv", "etrq", "esbq", "incp", "subp", "esbg", "esbi", "esbd", "esbm", "esbs", "etre", "rflx", "eflg", "rdlt"]
writeall(joinpath(OUTD, "default.prm"), hParameters, PARK)
