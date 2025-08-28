using PlotlyJS

include("reader.jl")
include("fuggvenyek.jl")


#=
files = readdir("test_dir");
plots = []
for file in files
  push!(plots,scatter(y=read(h5open("test_dir/$(file)")["10/ATHz"]), name=file)) 
end
plot(Plot([plots...], merge(lout_general,lout_effic)))
=#

# frequencies = [0.35e12, 0.5e12, 1e12, 1.5e12, 2e12, 3e12]


files = readdir("./results/ZnTe_centralFreq/")
plots = []

for file in files
    push!(plots, scatter(x = read(h5open("./results/ZnTe_centralFreq/$(file)")["nu"]),
                         y=read(h5open("./results/ZnTe_centralFreq/$(file)")["40/ATHz"]), name=file))
end

plot(Plot([plots...], merge(lout_general, lout_spectr)))

# TO PLOT ETALONS THICKNESSES AS A FUNCTION OF THE THZ FREQUENCIES
#=

frequencies = 0.3e12:1e10:3e12

etalonThicknesses = 3e8 /2 ./ frequencies

λ_pump = 1.7e-6

Lambdas = domainPeriod.(frequencies, λ_pump, 300, 2)

# Define traces
trace1 = scatter(
    x = frequencies * 1e-12,
    y = Lambdas * 1e3,
    name = "Domain Period",
    line = attr(color = "blue"),
    yaxis = "y1"
)

trace2 = scatter(
    x = frequencies *1e-12,
    y = etalonThicknesses * 1e6,
    name = "Etalon Thickness",
    line = attr(color = "red"),
    yaxis = "y2"
)

trace3 = scatter(
    x = frequencies *1e-12,
    y =  etalonThicknesses * 2e6,
    name = "2 X Etalon Thickness",
    line = attr(color = "red", dash = "dash"),
    yaxis = "y2"
)

trace4 = scatter(
    x = frequencies *1e-12,
    y =  etalonThicknesses * 3e6,
    name = "3 X Etalon Thickness",
    line = attr(color = "red", dash = "dot"),
    yaxis = "y2"
)


pecsGT = fill(140e-6, length(frequencies) )

trace5 = scatter(
    x = frequencies*1e-12, 
    y = pecsGT * 1e6,
    name = "Pécs current GT etalon (alredy fragile)",
    mode = "lines",
    line = attr(color = "black"),
    yaxis= "y2"
)

# Define layout
layout = Layout(
    title = "Etalon Thickness and Domain Period vs Frequency",
    xaxis = attr(
        title = "Frequency (THz)"
    ),
    yaxis = attr(
        title = "Domain Period (mm)",
        titlefont = attr(color = "blue"),
        tickfont = attr(color = "blue")
    ),
    yaxis2 = attr(
        title = "Etalon Thickness (μm)",
        overlaying = "y",
        side = "right",
        titlefont = attr(color = "red"),
        tickfont = attr(color = "red")
    ),
    legend = attr(
        x = 0.69,
        y = 0.99
    )
)

# Create the plot
plot([trace1, trace2, trace3, trace4, trace5], layout)
=#
