# Sweep for τ variable

include("main.jl")

taus = 25e-15:25e-15:200e-15

frequencies = [0.2e12, 0.3e12, 0.5e12, 0.75e12, 1]

@threads for tau in taus 
  runcalc(tau)
end
