# Robust numerical count: solve with several random seeds, pool all solutions, and certify the pooled set.
# The number of DISTINCT certified solutions is a rigorous lower bound for the number of solutions; a path
# lost in one run is usually found in another.   usage: julia -t 6 count_hc_union.jl system_file.jl seed1 seed2 ...
using HomotopyContinuation
include(ARGS[1])
pool = Vector{Vector{ComplexF64}}()
best = 0
for s in ARGS[2:end]
    t0 = time()
    res = solve(F; start_system = :polyhedral, show_progress = false, seed = parse(UInt32, s))
    append!(pool, solutions(res))
    cert = certify(F, pool; show_progress = false)
    global best = ndistinct_certified(cert)
    println("seed ", s, ": finite ", nsolutions(res), ", failed ", nfailed(res), ", real ", nreal(res),
            "; pooled distinct certified so far: ", best, ", distinct certified real: ", ndistinct_real_certified(cert),
            "  (", round(time() - t0; digits = 1), " s)")
    flush(stdout)
    global pool = [Vector{ComplexF64}(solution_approximation(c)) for c in distinct_certificates(cert)]
end
println("RESULT lower bound on the number of solutions: ", best)
