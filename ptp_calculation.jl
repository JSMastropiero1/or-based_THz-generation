include("reader.jl")
include("fuggvenyek.jl")

using Printf
using Peaks
using Statistics



file_path = "./results/manuscript/GaP/1.0-THz/300 fs"

function PeakToPeakDistance(file_path)

    file_data = readData(file_path)

    zvals = read(h5open(file_path)["zsave"])
    cry_length = read(h5open(file_path)["inp/z_end"])
    idxExit = findnearest(zvals, cry_length*1e3)

    zExit = zvals[idxExit] * 1e3

    # println(typeof(zExit))

    # @printf "%.2f" zExit
    mkdir(file_path*"-exports/")


    file_data.exportTHzField(zExit)

    thz_field = readdlm(file_path*"-exports/thz_field-$(zExit)mm.txt", '\t', Float64, '\n')

    maxima = findmaxima(thz_field[:,2])# All the maxima
    minima = findmaxima(-1 .* thz_field[:,2])

    indexPeaks, pulsePeaks = peakheights(maxima; min=0.4) # The maxima I'm interested in
    indexValleys, pulseValleys = peakheights(minima; min=0.4)

    # plotField = []

    # push!(plotField, scatter(x = thz_field[:,1], y = thz_field[:,2], line=attr(color = "red"), name= "THz field") )
    # push!(plotField, scatter(x = thz_field[indexPeaks,1], y = thz_field[indexPeaks,2],
    #                          mode= "markers",
    #                          marker = attr(symbol = "triangle-up", color= "black", size= 10), name= "Peaks" ) )
    # push!(plotField, scatter(x = thz_field[indexValleys, 1], y = thz_field[indexValleys,2],
    #                          mode= "markers",
    #                          marker= attr(symbol = "triangle-down", color= "blue", size = 10), name= "Valleys") )

    # display(plot(Plot([plotField...], merge(lout_general, lout_thz))))

    # println(thz_field[indexPeaks, 1])

    pulsePeriod = Float64[]

    ################################################################################
    # AVERAGE DISTANCE BETWEEN PULSE PEAKS AND VALLEYS
    ################################################################################
    for ii in eachindex(indexPeaks)
        for jj in 1:ii-1
            push!(pulsePeriod, abs( (thz_field[indexPeaks[ii],1] - thz_field[indexPeaks[jj],1]) / (ii-jj) ) )
        end
    end
    println("The pulse period is ("*(@sprintf("%.5f", mean(pulsePeriod)))*"±"*(@sprintf("%.5f", std(pulsePeriod)))*") ps. \n\n")


    ################################################################################
    # DISTANCES BETWEEN PULSE PEAKS AND VALLEYS
    ################################################################################
    for ii in 2:length(indexPeaks)
        print("Time interval between peaks $(ii) and $(ii-1) is $(thz_field[indexPeaks[ii],1] - thz_field[indexPeaks[ii-1],1]) ps\n")
    end

    print("\n\n")

    for ii in 2:length(indexValleys)
        print("Time interval between valleys $(ii) and $(ii-1) is $(thz_field[indexValleys[ii],1] - thz_field[indexValleys[ii-1],1]) ps\n")
    end


    rm(file_path*"-exports/thz_field-$(zExit)mm.txt")
    rm(file_path*"-exports/", recursive= true)

end

PeakToPeakDistance(file_path)
