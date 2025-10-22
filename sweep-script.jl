
# Sweep for τ variable

include("main.jl")

# taus = 50e-15:150e-15:0.9e-12

frequencies = [1e12, 2e12, 2.5e12, 3e12,  3.5e12, 4e12]

folderPath =  "./results/GaP_pulseDuration/"

taus = [50e-15, 70e-15, 80e-15, 100e-15, 110e-15, 120e-15, 150e-15, 175e-15, 200e-15, 300e-15, 400e-15, 500e-15]

# names = [folderPath*"1.5THz", folderPath*"2THz", folderPath*"2.5THz", folderPath*"3THz", folderPath*"4THz", folderPath*"5THz"]
# names = [folderPath*"0.5", folderPath*"1", folderPath*"1.5", folderPath*"2", folderPath*"2.5"]
names = [folderPath*string(taus[1]), folderPath*string(taus[2]), folderPath*string(taus[3]),
         folderPath*string(taus[4]), folderPath*string(taus[5]), folderPath*string(taus[6]),
         folderPath*string(taus[7]), folderPath*string(taus[8]), folderPath*string(taus[9]),
         folderPath*string(taus[10]), folderPath*string(taus[11]), folderPath*string(taus[12])]


#=
etalon1 = [frequencies[1], names[1], crystal_lengths[1]]
etalon2 = [frequencies[2], names[2], crystal_lengths[2]]
etalon3 = [frequencies[3], names[3], crystal_lengths[3]]
etalon4 = [frequencies[4], names[4], crystal_lengths[4]]
etalon5 = [frequencies[5], names[5], crystal_lengths[5]]
etalon6 = [frequencies[6], names[6], crystal_lengths[6]]

etalons = [etalon1, etalon2, etalon3, etalon4, etalon5, etalon6]
=#
# steps = 0.5e-6:0.5e-6:2.5e-6
gt_TimeDelays = [1, 2, 3, 4] ./ (2.5e12)

etalon1 = [gt_TimeDelays[1], names[1]]
etalon2 = [gt_TimeDelays[2], names[2]]
etalon3 = [gt_TimeDelays[3], names[3]]
etalon4 = [gt_TimeDelays[4], names[4]]
################################################################

param1 = [taus[1], names[1]]
param2 = [taus[2], names[2]]
param3 = [taus[3], names[3]]
param4 = [taus[4], names[4]]
param5 = [taus[5], names[5]]
param6 = [taus[6], names[6]]
param7 = [taus[7], names[7]]
param8 = [taus[8], names[8]]
param9 = [taus[9], names[9]]
param10 = [taus[10], names[10]]
param11 = [taus[11], names[11]]
param12 = [taus[12], names[12]]

params = [param1, param2, param3, param4, param5, param6, param7, param8, param9, param10, param11, param12]

@threads for param in params
  runcalc(userInputs(tau = param[1],
                     DB_Name = param[2])
          )
end

