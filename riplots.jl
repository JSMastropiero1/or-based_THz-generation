using PlotlyJS

include("fuggvenyek.jl")
include("typedefs.jl")
include("input.jl")
include("datafuncs.jl")

inputs = userInputs()

λ_pump = inputs.lambda0
N = inputs.N
T = inputs.T


dfreq = 3e8/λ_pump * 1.2 / N

frequencies = (0:N-1) * dfreq

wavelengths = 3e8 ./ frequencies

wavelengths_op = 0.5e-6:0.005e-6:15e-6

# 0 = LN
# 2 = ZnTe
# 3 = GaP
# 4 = GaAs
# 7 = ZnSe

cry_dict = Dict(0=>"LN", 2=>"ZnTe", 3=>"GaP", 4=>"GaAs", 7=>"ZnSe")

crystals = [3, 4]

plotsTHz = []

for cry in crystals
    nTHz = nTHzo.(2*pi.*frequencies, T, cry)
    nGr = fill(ngp(λ_pump, T, cry), length(frequencies))
    push!(plotsTHz, scatter(x = frequencies, y = nTHz, name = "$(cry_dict[cry]) THz Ref. Index"))
    push!(plotsTHz, scatter(x = frequencies, y = nGr, name = "$(cry_dict[cry]) Group Index at $(λ_pump)"))
end

plotsOp = []

for cry in crystals
    nOp = neo.(wavelengths_op, T, cry)
    nGr = ngp.(wavelengths_op, T, cry)
    push!(plotsOp, scatter(x = wavelengths_op, y = nOp, name= "$(cry_dict[cry]) Optical Ref. Index"))
    push!(plotsOp, scatter(x = wavelengths_op, y = nGr, name= "$(cry_dict[cry]) Group Index"))
end


plot([Plot([plotsTHz...]) ; Plot([plotsOp...])])


