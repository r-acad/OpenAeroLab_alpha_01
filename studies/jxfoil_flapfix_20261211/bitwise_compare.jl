# D-1 fix study (11 Dec 2026): exact comparison of two bitwise_default.jl outputs (main checkout vs worktree).
#   julia --startup-file=no bitwise_compare.jl <main.bin> <worktree.bin>
a = read(ARGS[1]); b = read(ARGS[2])
println("files: ", length(a), " and ", length(b), " bytes; byte-identical: ", a == b)
# per-case count (keys are the text lines that start each record)
function keys_of(f)
    ks = String[]; io = IOBuffer(read(f))
    while !eof(io)
        k = readline(io); push!(ks, k)
        occursin(" ERROR ", k) && continue
        n = read(io, Int64); nd = startswith(k, "DUAL") ? 4 : 1      # dual records: values + 3 directions
        skip(io, 16 * n * nd)
    end
    ks
end
ka = keys_of(ARGS[1]); kb = keys_of(ARGS[2])
println("records: ", length(ka), " and ", length(kb), "; same keys in the same order: ", ka == kb,
        "; error records: ", count(k -> occursin(" ERROR ", k), ka), " and ", count(k -> occursin(" ERROR ", k), kb),
        "; dual records: ", count(k -> startswith(k, "DUAL"), ka))
exit(a == b && ka == kb ? 0 : 1)
