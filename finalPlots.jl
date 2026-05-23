using PlotlyJS, Colors, Printf

include("fuggvenyek.jl")
include("typedefs.jl")
include("input.jl")
include("datafuncs.jl")


####################################################################################################
########################################### FUNCTIONS ##############################################
####################################################################################################

function colorCrystal(cry)
    if cry == 3 # GaP
        color_ = "blue"
    elseif cry == 4 # GaAs
        color_ = "red"
    end
    return color_
end

function markerCrystal(cry)
    if cry == 3 # GaP
        marker_ = "5" # triangle up
    elseif cry == 4 # GaAs
        marker_ = "1" # square
    end
    return marker_
end

function optimalTauCrystal(cry, frequencies)
    tau_optimal_ = zeros(length(frequencies))
    if cry == 3 # GaP
        tau_optimal_ = [400, 200, 150, 140, 100, 80, 70, 70, 60, 50] .* 1e-15
    elseif cry == 4 # GaAs
        tau_optimal_ = [500, 160, 140, 140, 120, 100, 90, 60, 60, 50] .* 1e-15
    end
    return tau_optimal_
end

function optimalLengthCrystal(cry, frequencies)
    length_optimal_ = zeros(length(frequencies))
    if cry == 3 #GaP
        length_optimal_ = [0, 0, 0, 0, 0, 0, 0, 0, 0, 0] .* 1e-3
    elseif cry == 4 # GaAs
        length_optimal_ = [0, 0, 8.81, 6.75, 0, 0, 0, 0, 0, 0 ] .* 1e-3
    end
    return length_optimal_
        

####################################################################################################
############################################ PLOTS #################################################
####################################################################################################

frequencies = (0.5:0.5:5) .* 1e12

cry_dict = Dict(0=>"LN", 2=>"ZnTe", 3=>"GaP", 4=>"GaAs", 7=>"ZnSe")
crystals = [3, 4]

plotOpTau = []

for cry in crystals
    tau_optimal = optimalTauCrystal(cry, frequencies)
    push!(plotOpTau, scatter(x = frequencies .* 1e-12, y = tau_optimal .* 1e15, name = cry_dict[cry],
                             marker = attr(color = colorCrystal(cry), symbol= markerCrystal(cry), size = 10),
                             line = attr(dash = "solid", color = colorCrystal(cry))
                             )
          )
end

display(
    plot([plotOpTau...],
         merge(lout_general, Layout(xaxis = attr(title = "Frequency (THz)"),
                                    yaxis = attr(title = "Optimal τ (fs)"),
                                    legend = attr(x = 1, y = 1, xanchor = "right", yanchor= "top" ))
               )
         )
)


