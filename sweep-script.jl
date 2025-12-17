


# Sweep for τ variable
using Printf

include("input.jl")
include("main.jl")

working_dir  =  "./results/manuscript/GaP/"

thz_frequencies = (0.5:0.5:5) .* 1e12
taus_long = (200:100:600) .* 1e-15
taus_short = (50:10:150) .* 1e-15
taus = Float64[]

for ii in eachindex(taus_short)
    push!(taus, taus_short[ii])
end

for ii in eachindex(taus_long)
    push!(taus, taus_long[ii])
end

#=
names = []

for ii in eachindex(taus)
    push!(names, working_dir*(@sprintf("%3.0f fs", taus[ii]*1e15) ) )
end
=#

simu_paths = String[]

for (path, dirs, files) in walkdir(working_dir)
    for dir in dirs
        push!(simu_paths, joinpath(path,dir)*"/")
    end
end

inputs = userInputs()

λ_pump = inputs.lambda0
T = inputs.T
crystal = inputs.cry

ngp(λ_pump, T, crystal)
ngp(λ_pump/2, T, crystal)


iter = zip(simu_paths, thz_frequencies)

for (simu_path, freq) in iter
    Λ = domainPeriod(freq, λ_pump, T, crystal)
    @threads for tau in taus
        name = simu_path*@sprintf("%3.0f fs", tau*1e15)
        runcalc(userInputs(tau = tau,
                           period_length = Λ,
                           nu0 = freq + 1e11*(1 - 2*rand()),
                           z_end = Λ * 5,
                           DB_Name = name)
                )
    end
end
#########################################################################
#=
@threads for param in params
  runcalc(userInputs(tau = param[1],
                     DB_Name = param[2])
          )
end
=#
