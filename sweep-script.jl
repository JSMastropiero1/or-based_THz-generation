# Sweep for τ variable

include("main.jl")

# taus = 50e-15:150e-15:0.9e-12

frequencies = [0.35e12, 0.5e12, 1e12, 1.5e12,  2e12, 3e12]

folderPath =  "./results/frequencies/"

names = [folderPath*"0.35THz", folderPath*"0.5THz", folderPath*"1THz", folderPath*"1.5THz", folderPath*"2THz", folderPath*"3THz"]

#=
crystal_lengths = [3 * domainPeriod(2*pi*frequencies[1], 1.7e-6, 300, 2),
                   3 * domainPeriod(2*pi*frequencies[2], 1.7e-6, 300, 2),
                   3 * domainPeriod(2*pi*frequencies[3], 1.7e-6, 300, 2),
                   3 * domainPeriod(2*pi*frequencies[4], 1.7e-6, 300, 2),
                   3 * domainPeriod(2*pi*frequencies[5], 1.7e-6, 300, 2),
                   3 * domainPeriod(2*pi*frequencies[6], 1.7e-6, 300, 2)]
=#
crystal_lengths = 3*domainPeriod.(frequencies, 1.7e-6, 300, 2)

etalon1 = [frequencies[1], names[1], crystal_lengths[1]]
etalon2 = [frequencies[2], names[2], crystal_lengths[2]]
etalon3 = [frequencies[3], names[3], crystal_lengths[3]]
etalon4 = [frequencies[4], names[4], crystal_lengths[4]]
etalon5 = [frequencies[5], names[5], crystal_lengths[5]]
etalon6 = [frequencies[6], names[6], crystal_lengths[6]]

etalons = [etalon1, etalon2, etalon3, etalon4, etalon5, etalon6]

#=
params1 = [taus[1], names[1]]
params2 = [taus[2], names[2]]
params3 = [taus[3], names[3]]
params4 = [taus[4], names[4]]
params5 = [taus[5], names[5]]
params6 = [taus[6], names[6]]

params = [params1, params2, params3, params4, params5, params6]
=#

@threads for etalon in etalons
  runcalc(userInputs(nu0 = etalon[1],
                     DB_Name = etalon[2],
                     z_end = etalon[3]
                     )
          )
end
