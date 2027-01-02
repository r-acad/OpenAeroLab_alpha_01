# twin.jl <JXfoil> <copy> : a scratch copy of JXfoil with every single-precision number in double precision (TEMP_DELETEABLE/pan_f64). For checks of derivatives only: it is not XFOIL's arithmetic any more.
src, dst = ARGS[1], ARGS[2]; isdir(dst) && error("exists: $dst"); cp(src, dst); n = d = 0
for (root, _, files) in walkdir(joinpath(dst, "src")), f in files; endswith(f, ".jl") || continue; p = joinpath(root, f); s = replace(read(p, String), "\r\n" => "\n"); global n, d
    own = r"@inline function _xfoil_(psilin_atan2|log|atan2)\([^\n]*::Float32[^\n]*\n.*?\n    end\nend\n"s      # the rounded log and arctangent: the double versions stand beside them
    d += length(collect(eachmatch(own, s))); s = replace(s, own => "")
    n += length(collect(eachmatch(r"\bFloat32\b", s))) + length(collect(eachmatch(r"(?<![A-Za-z_0-9.])[0-9]+\.?[0-9]*f-?[0-9]+", s)))
    s = replace(s, r"\bFloat32\b" => "Float64", r"(?<![A-Za-z_0-9.])([0-9]+\.?[0-9]*)f(-?[0-9]+)" => s"\1e\2"); chmod(p, 0o644); write(p, s); end
println(n, " places changed, ", d, " functions taken out, in ", dst)
