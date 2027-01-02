# the largest distance from the reference at each setting, cases with a limit, plain sections and flaps apart
using Printf
include_string(Main, replace(join(readlines(ARGS[1])[1:11], "\n"), "println(" => "identity(", "@printf(" => "@sprintf(", "@__DIR__" => repr(dirname(abspath(ARGS[1])))))
for n in (160, 240, 320), c in S3, fl in (false, true)
    ks = [k for k in keys(ref) if occursin(r"flap[+-]", k) == fl]; f(g) = maximum(g(k) for k in ks)
    @printf("%d %.2f %s: lift %.4f (%.2f %% where above 0.2), drag %.2f %%, lowest Cp %.3f, %d cases\n", n, c, fl ? "flap " : "plain", f(k -> abs(cases[k][(n, c)].cl - ref[k].cl)), f(k -> abs(ref[k].cl) > .2 ? 100abs(cases[k][(n, c)].cl / ref[k].cl - 1) : 0.0), f(k -> 100abs(cases[k][(n, c)].cd / ref[k].cd - 1)), f(k -> abs(cases[k][(n, c)].cp - ref[k].cp)), length(ks))
end
