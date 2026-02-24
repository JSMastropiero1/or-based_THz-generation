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

crystals = [2]

ngp(λ_pump, 300, crystals[1])
ngp(λ_pump/2, 300, crystals[1])

plotsTHz = []
plotsOp = []
plotsAbs = []



for cry in crystals
    nTHz = nTHzo.(2*pi.*frequencies, T, cry)
    nGr_fixed = fill(ngp(λ_pump, T, cry), length(frequencies))
    push!(plotsTHz, scatter(x = frequencies .* 1e-12, y = nTHz, name = "$(cry_dict[cry]) THz Ref. Index", yaxis = "y1"))
    push!(plotsTHz, scatter(x = frequencies .* 1e-12, y = nGr_fixed, name = "$(cry_dict[cry]) Group Index at $(λ_pump*1e6) μm", yaxis = "y1"))
    # push!(plotsTHz, scatter(x = frequencies .* 1e-12, y = aTHz*1e2, name = "$(cry_dict[cry]) Absoption", yaxis = "y2"))
    nOp = neo.(wavelengths_op, T, cry)
    nGr = ngp.(wavelengths_op, T, cry)
    push!(plotsOp, scatter(x = wavelengths_op * 1e6, y = nOp, name= "$(cry_dict[cry]) Optical Ref. Index"))
    push!(plotsOp, scatter(x = wavelengths_op * 1e6, y = nGr, name= "$(cry_dict[cry]) Group Index"))
    #
    absorptionTHz = aTHzo(2*pi.*frequencies, T, cry)
    push!(plotsAbs, scatter(x = frequencies .* 1e-12, y = absorptionTHz*1e2, name = "($cry_dict[cry]) Absoption"))
    
end


display(plot([plotsAbs...], Layout(xaxis_title = "Frequency (THz)",
                                   yaxis_title = "Absorption Coefficient (cm-1)")
             )
        )

display(plot([plotsTHz...], Layout(xaxis_title= "Frequency (THz)",
                                   yaxis= attr(title = "Refractive Index")
                                   )
             )
        )

display(plot([plotsOp...], Layout(xaxis_title= "Wavelength (μm)", yaxis_title="Refractive Index") ) )

# plot([Plot([plotsTHz...]) ; Plot([plotsOp...])])
