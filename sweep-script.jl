

# Sweep for τ variable
using Printf

include("main.jl")

dir  =  "./results/GaP_pulseDuration_3THz/"

taus = (100:100:600) .* 1e-15
taus_short = (50:10:150) .* 1e-15
pulse_numbers = 1:1:6

names = []

for ii in eachindex(taus)
    push!(names, dir*(@sprintf("%3.0f fs", taus[ii]*1e15) ) )
end


params = []

for ii in eachindex(taus)
    param_tmp = [taus[ii], names[ii]]
    push!(params, param_tmp)
end


@threads for param in params
  runcalc(userInputs(tau = param[1],
                     DB_Name = param[2])
          )
end

