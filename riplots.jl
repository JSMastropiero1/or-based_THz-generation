using PlotlyJS

include("fuggvenyek.jl")
include("typedefs.jl")
include("input.jl")
include("datafuncs.jl")

inputs = userInputs()

λ_pump = inputs.lambda0
N = inputs.N
T = inputs.T


dfreq = 3e8/λ_pump * 2.2 / N

frequencies = (0:N-1) .* dfreq

wavelengths = 3e8 ./ frequencies

wavelengths_op = 0.5e-6:0.005e-6:15e-6

# 0 = LN
# 2 = ZnTe
# 3 = GaP
# 4 = GaAs
# 7 = ZnSe

cry_dict = Dict(0=>"LN", 2=>"ZnTe", 3=>"GaP", 4=>"GaAs", 7=>"ZnSe")

crystals = [3, 4]

ngp(λ_pump, 300, crystals[1])
ngp(λ_pump/2, 300, crystals[1])

plotsTHz = []
plotsOp = []
plotsAbs = []



for cry in crystals
    if cry == 3
        lineAttr  = "solid"
    else
        lineAttr  = "dash"
    end
    nTHz = nTHzo.(2*pi.*frequencies, T, cry)
    nGr_fixed = fill(ngp(λ_pump, T, cry), length(frequencies))
    push!(plotsTHz, scatter(x = frequencies .* 1e-12, y = nTHz, name = "$(cry_dict[cry]) THz Ref. Index", yaxis = "y1",
                            line = attr(dash = lineAttr, color = "black") ) )
    # push!(plotsTHz, scatter(x = frequencies .* 1e-12, y = nGr_fixed,
    #                         name = "$(cry_dict[cry]) Group Index at "*@sprintf("%.1f μm",λ_pump*1e6), yaxis = "y1",
    #                         line = attr(dash = lineAttr)
    #                         )

    # push!(plotsTHz, scatter(x = frequencies .* 1e-12, y = aTHz*1e2, name = "$(cry_dict[cry]) Absoption", yaxis = "y2"))
    nOp = neo.(wavelengths_op, T, cry)
    nGr = ngp.(wavelengths_op, T, cry)
    push!(plotsOp, scatter(x = wavelengths_op * 1e6, y = nOp, name= "$(cry_dict[cry]) Optical Ref. Index"))
    push!(plotsOp, scatter(x = wavelengths_op * 1e6, y = nGr, name= "$(cry_dict[cry]) Group Index"))
    #
    absorptionTHz = @. 4 * pi * frequencies / 3e8 * abs( imag( sqrt( complex( er(2*pi.*frequencies, T, cry) ) ) ) )
    absorptionTHz[absorptionTHz .> 1e4] .= 1e4
    push!(plotsTHz, scatter(x = frequencies .* 1e-12, y = absorptionTHz*1e-2, name = "$(cry_dict[cry]) Absoption", yaxis= "y2",
                            line = attr(dash = lineAttr, color = "blue") ) )
    
end


# display(plot([plotsAbs...], merge(lout_general,Layout(xaxis_title = "Frequency (THz)",yaxis_title = "Absorption Coefficient (cm-1)")))) 

display(plot([plotsTHz...], merge(lout_general,Layout(xaxis_title= "Frequency (THz)",yaxis= attr(title = "Refractive Index"),
                                                      yaxis2 = attr(title = "Absoption Coefficient (cm-1)",
                                                                    overlaying = "y",
                                                                    side = "right",
                                                                    color = "blue",
                                                                    coloraxis = attr(cauto = true,
                                                                                     colorbar = attr(bgcolor = "blue",
                                                                                                     bordercolor = "blue",
                                                                                                     outlinecolor = "blue",
                                                                                                     tickcolor = "blue"))
                                                                    ),
                                                      legend= attr(x= 0, y= 1, font = attr(size = 24))
                                                      )
                                  )
             )
        )

# display(plot([plotsOp...], merge(lout_general, Layout(xaxis_title= "Wavelength (μm)", yaxis_title="Refractive Index") )  ) )
