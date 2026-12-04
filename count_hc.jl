# Count the solutions of the critical-point equations numerically (polyhedral homotopy), then certify
# them with interval arithmetic.  usage: julia -t 6 count_hc.jl system_file.jl [seed]
using HomotopyContinuation
include(ARGS[1])
t0 = time()
seed = length(ARGS) > 1 ? parse(UInt32, ARGS[2]) : UInt32(20261203)
res = solve(F; start_system = :polyhedral, show_progress = false, seed = seed)
println("paths tracked: ", length(path_results(res)), "   finite solutions: ", nsolutions(res),
        "   nonsingular: ", nnonsingular(res), "   singular: ", nsingular(res),
        "   at infinity: ", nat_infinity(res), "   failed: ", nfailed(res), "   real: ", nreal(res),
        "   seconds: ", round(time() - t0; digits = 1))
t1 = time()
cert = certify(F, res; show_progress = false)
println("certified solutions: ", ncertified(cert), "   distinct certified: ", ndistinct_certified(cert),
        "   distinct certified real: ", ndistinct_real_certified(cert), "   seconds: ", round(time() - t1; digits = 1))
