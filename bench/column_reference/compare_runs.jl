# Field-by-field comparison of two reference_runs.jl outputs: for every layer of every run, the largest
# element-wise relative difference and whether it is bit-identical.
using Serialization, Printf
a = deserialize(ARGS[1]); b = deserialize(ARGS[2]); rtol = length(ARGS) > 2 ? parse(Float64, ARGS[3]) : 1e-6
function compare(a, b, rtol)
worst = 0.0; fails = String[]; identical = 0; n = 0
for run in sort(collect(keys(a)))
    haskey(b, run) || (push!(fails, "$run: missing"); continue)
    for (k, x) in a[run]
        n += 1
        haskey(b[run], k) || (push!(fails, "$run.$k: missing"); continue)
        y = b[run][k]
        size(x) == size(y) || (push!(fails, "$run.$k: size $(size(x)) vs $(size(y))"); continue)
        isequal(x, y) && (identical += 1; continue)
        m = isnan.(x) .| isnan.(y)
        if any(isnan.(x) .!= isnan.(y))
            push!(fails, "$run.$k: NaN pattern differs"); continue
        end
        xs, ys = x[.!m], y[.!m]
        # Element by element, relative to each value; values below 1e-6 of the field's largest
        # are compared against that floor, so round-off on near-zero entries is not amplified.
        scale = max(maximum(abs, xs; init=0.0), 1e-300)
        r = maximum(abs.(xs .- ys) ./ max.(abs.(xs), 1e-6 * scale); init=0.0)
        worst = max(worst, r)
        r > rtol && push!(fails, @sprintf("%s.%s: max relative difference %.3e", run, k, r))
    end
end
return n, identical, worst, fails
end
n, identical, worst, fails = compare(a, b, rtol)
@printf("%d layers compared, %d bit-identical; largest relative difference %.3e (tolerance %.0e)\n", n, identical, worst, rtol)
isempty(fails) ? println("PASS") : (println("FAIL"); foreach(println, fails))
