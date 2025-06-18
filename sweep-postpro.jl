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

frequencies = [0.35e12, 0.5e12, 1e12, 1.5e12, 2e12, 3e12]

frequencies = 0.5e12:1e11:3e12

etalonThicknesses = 3e8 /2 ./ frequencies

Lambdas = domainPeriod.(2*pi*frequencies, 1.7e-6, 2, 300)

# Define traces
trace1 = scatter(
    x = frequencies * 1e-12,
    y = etalonThicknesses * 1e6,
    name = "Etalon Thickness (um)",
    line = attr(color = "blue"),
    yaxis = "y1"
)

trace2 = scatter(
    x = frequencies *1e-12,
    y = Lambdas * 1e6,
    name = "Domain Period (um)",
    line = attr(color = "red"),
    yaxis = "y2"
)

trace3 = scatter(
    x = frequencies *1e-12,
    y =  Lambdas * 2e6,
    name = "2 X Domain Period (um)",
    line = attr(color = "red", dash = "dash"),
    yaxis = "y2"
)

trace4 = scatter(
    x = frequencies *1e-12,
    y =  Lambdas * 3e6,
    name = "3 X Domain Period (um)",
    line = attr(color = "red", dash = "dot"),
    yaxis = "y2"
)


# Define layout
layout = Layout(
    title = "Etalon Thickness and Domain Period vs Frequency",
    xaxis = attr(
        title = "Frequency (THz)"
    ),
    yaxis = attr(
        title = "Etalon Thickness (μm)",
        titlefont = attr(color = "blue"),
        tickfont = attr(color = "blue")
    ),
    yaxis2 = attr(
        title = "Domain Period (μm)",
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
plot([trace1, trace2, trace3, trace4], layout)
