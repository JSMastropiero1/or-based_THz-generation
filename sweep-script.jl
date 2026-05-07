# Sweep for τ variable
using Printf

include("input.jl")
include("main.jl")
#=
working_dir  =  "./results/manuscript/GaAs/"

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
                           nu0 = freq + 0.1e11*(1 - 2*rand()),
                           z_end = Λ * 15,
                           DB_Name = name)
                )
    end
end
=#
#########################################################################
#=
@threads for param in params
  runcalc(userInputs(tau = param[1],
                     DB_Name = param[2])
          )
end
=#
#########################################################################

# LIDT
# ZnTe ~=  > 100 GW / cm^2
# GaP ~= 60 GW / cm^2
# GaAs ~= < 200 GW / cm^2
#=
working_dir = "./results/manuscript/GaP/pulse_sequence/"


inputs = userInputs()

λ_pump = inputs.lambda0
T = inputs.T
crystal = inputs.cry

Λ_centFreq = domainPeriod(4e12, λ_pump, T, crystal)

periodNumbers = (1:15) .* Λ_centFreq

# intensities = [1e-2, 1e-1, 1, 1e1, 3e1, 6e1] .* 1e13 # 1 GW / cm^2 = 1e13 W/m^2
# intensities = [1e-2, 1e-1, 1, 2, 5, 1e1, 2e1, 3e1, 5e1, 1e2] .* 1e13

names = String[]

for ii in eachindex(periodNumbers)
    push!(names, working_dir*(@sprintf("%02i periods_1GW-cm^-2", ii) ) )
end

ngp(λ_pump, T, crystal)
ngp(λ_pump/2, T, crystal)


@threads for ii in eachindex(periodNumbers)
    runcalc(userInputs(period_length = Λ_centFreq,
                       I0 = 1e13,
                       z_end = periodNumbers[ii],
                       DB_Name = names[ii])
            )
end

names = String[]

for ii in eachindex(periodNumbers)
    push!(names, working_dir*(@sprintf("%02i periods_3GW-cm^-2", ii) ) )
end


@threads for ii in eachindex(periodNumbers)
    runcalc(userInputs(period_length = Λ_centFreq,
                       I0 = 3e13,
                       z_end = periodNumbers[ii],
                       DB_Name = names[ii])
            )
end
=#
############################################################################

working_dir = "./results/manuscript/GaP/2.0-THz/"

inputs = userInputs()

λ_pump = inputs.lambda0
T = inputs.T
crystal = inputs.cry
τ = inputs.tau
Λ_gap = domainPeriod(2e12, λ_pump, T, crystal)

taus_long = (200:100:600) .* 1e-15
taus_short = (50:10:150) .* 1e-15
taus = Float64[]
# chirped_taus = (1:1:15) .* 1e-12
# intensities = [1, 5, 10, 15, 20, 25] .* 1e13

# numberPulses = (2:1:15)

for ii in eachindex(taus_short)
    push!(taus, taus_short[ii])
end

for ii in eachindex(taus_long)
    push!(taus, taus_long[ii])
end

names = []

for ii in eachindex(taus)
    push!(names, working_dir*(@sprintf("%3i fs", taus[ii]*1e15 ) ) )
    # push!(names, working_dir*(@sprintf("%2i GW ÷ cm^2", intensities[ii]*1e-13 ) ) )
end


ngp(λ_pump, T, crystal)
ngp(λ_pump/2, T, crystal)


@threads for ii in eachindex(taus)
    runcalc(userInputs(tau = taus[ii],
                       period_length = Λ_gap,
                       z_end = Λ_gap * 25,
                       DB_Name = names[ii])
            )
end

working_dir = "./results/manuscript/GaAs/2.0-THz/"
crystal = 4
Λ_gaas = domainPeriod(2e12, λ_pump, T, crystal)

names = []
for ii in eachindex(taus)
    push!(names, working_dir*(@sprintf("%3i fs", taus[ii]*1e15 ) ) )
end


@threads for jj in eachindex(taus)
    runcalc(userInputs(tau = taus[ii],
                       period_length = Λ_gaas,
                       z_end =  Λ_gaas * 25,
                       DB_Name = names[jj],
                       cry = crystal,
                       MPAorder = 3)
            )
end

###########################################################################
