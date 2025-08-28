# Sweep for τ variable

include("main.jl")

# taus = 50e-15:150e-15:0.9e-12

frequencies = [0.3e12, 0.53e12, 0.67e12, 0.876e12,  1.1e12, 1.6e12]

folderPath =  "./results/ZnTe_centralFreq/"

# names = [folderPath*"1.5THz", folderPath*"2THz", folderPath*"2.5THz", folderPath*"3THz", folderPath*"4THz", folderPath*"5THz"]
# names = [folderPath*"0.5", folderPath*"1", folderPath*"1.5", folderPath*"2", folderPath*"2.5"]
names = [folderPath*string(frequencies[1]), folderPath*string(frequencies[2]), folderPath*string(frequencies[3]),
         folderPath*string(frequencies[4]), folderPath*string(frequencies[5]), folderPath*string(frequencies[6])]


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

param1 = [frequencies[1], names[1]]
param2 = [frequencies[2], names[2]]
param3 = [frequencies[3], names[3]]
param4 = [frequencies[4], names[4]]
param5 = [frequencies[5], names[5]]
param6 = [frequencies[6], names[6]]

params = [param1, param2, param3, param4, param5, param6]

@threads for param in params
  runcalc(userInputs(nu0 = param[1],
                     DB_Name = param[2])
          )
end

