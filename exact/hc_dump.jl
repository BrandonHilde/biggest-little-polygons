# Solve the local critical-point system and write every certified distinct solution to a text file.
# usage: julia -t N exact/hc_dump.jl system_file.jl out.txt seed1 [seed2 ...]
using HomotopyContinuation
include(abspath(ARGS[1]))          # include() would otherwise look next to this script
pool = Vector{Vector{ComplexF64}}()
for s in ARGS[3:end]
    t0 = time()
    res = solve(F; start_system = :polyhedral, show_progress = false, seed = parse(UInt32, s))
    append!(pool, solutions(res))
    cert = certify(F, pool; show_progress = false)
    global pool = [Vector{ComplexF64}(solution_approximation(c)) for c in distinct_certificates(cert)]
    println("seed ", s, ": finite ", nsolutions(res), ", failed ", nfailed(res), "; pooled distinct certified ", length(pool),
            ", real ", ndistinct_real_certified(cert), " (", round(time() - t0; digits = 1), " s)"); flush(stdout)
end
open(ARGS[2], "w") do io
    println(io, join(string.(variables(F)), " "))
    for x in pool
        println(io, join([string(real(z), " ", imag(z)) for z in x], " "))
    end
end
