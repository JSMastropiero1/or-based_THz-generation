using PlotlyJS, Colors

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

dir = "./results/manuscript/GaAs/2.0-THz/"

files = readdir(dir)
plotsEffic = []
plotsField = []
plotsSpect = [] 
plotsPumpEnt = []
plotsPumpExit = []
plotsPumpSpect = []


colors = distinguishable_colors(length(files), [RGB(1,1,1), RGB(0,0,0)], dropseed= true)
pcolors = map(color -> (red(color), green(color), blue(color)), colors)

zvals = read(h5open(dir*"$(files[1])")["zsave"])
idxEnt = findnearest(zvals, 0)
cry_length = read(h5open(dir*"$(files[1])")["inp/z_end"])
idxExit = findnearest(zvals, cry_length*1e3)
 
# INSERT CRYSTAL LENGTH (in mm units) WHERE YOU WOULD LIKE TO CHECK THE PROPERTIES
# z0 = 6.19
# idxExit = findnearest(zvals, z0*1e-3)

for nn in 1:length(files)

    # println(files[nn])
    push!(plotsEffic, scatter(x = read(h5open(dir*"$(files[nn])")["z"]) .* 1e3,
                              y = read(h5open(dir*"$(files[nn])")["effic"]) .* 100,
                              name= files[nn],
                              line =
                                  attr(color = RGB(pcolors[nn]...) )
                              )
          )

    push!(plotsField, scatter(x = read(h5open(dir*"$(files[nn])")["t"]) .* 1e12,
                              y=read(h5open(dir*"$(files[nn])")["$(idxExit)/ETHz"]) .* 1e-5,
                              name=files[nn],
                              line =
                                  attr(color = RGB(pcolors[nn]...) )
                              )
          )

    push!(plotsSpect, scatter(x = read(h5open(dir*"$(files[nn])")["nu"]) .* 1e-12,
                              y= read(h5open(dir*"$(files[nn])")["$(idxExit)/ATHz"]),
                              name=files[nn],
                              line =
                                  attr(color = RGB(pcolors[nn]...) )
                              )
          )

    push!(plotsPumpEnt, scatter(x = read(h5open(dir*"$(files[nn])")["t"]) .* 1e12,
                                y= read(h5open(dir*"$(files[nn])")["$(idxEnt)/Eop"]) .* 1e-13,
                                name=files[nn],
                                line =
                                    attr(color = RGB(pcolors[nn]...) )
                                )
 
          )
    
    push!(plotsPumpExit, scatter(x = read(h5open(dir*"$(files[nn])")["t"]) .* 1e12,
                                 y= read(h5open(dir*"$(files[nn])")["$(idxExit)/Eop"]) .* 1e-13,
                                 name=files[nn],
                                 line =
                                     attr(color = RGB(pcolors[nn]...) )
                                 )
          )
    
    push!(plotsPumpSpect, scatter(x = read(h5open(dir*"$(files[nn])")["nu"]) .* 1e-12,
                                  y= read(h5open(dir*"$(files[nn])")["$(idxExit)/Aop"]),
                                  name=files[nn],
                                  line =
                                      attr(color = RGB(pcolors[nn]...) )
                                  )
    )
 
end


# PLOTS 
display(plot(Plot([plotsEffic...], merge(lout_general, lout_effic))))

display(plot(Plot([plotsField...], merge(lout_general, lout_thz))))

display(plot(Plot([plotsSpect...], merge(lout_general, lout_spectr))))

display(plot(Plot([plotsPumpEnt...], merge(lout_general, lout_pmp))))

display(plot(Plot([plotsPumpExit...], merge(lout_general, lout_pmp)))) 

display(plot(Plot([plotsPumpSpect...], merge(lout_general, lout_spectr))))

##############################################################################################################
#=
dir = "./results/manuscript/ZnTe/1.0-THz/"
files = readdir(dir)
plotsEffic = []
plotsField = []
plotsSpect = []
plotsPumpEnt = []
plotsPumpExit = []
plotsPumpSpect = []


colors = distinguishable_colors(length(files), [RGB(1,1,1), RGB(0,0,0)], dropseed= true)
pcolors = map(color -> (red(color), green(color), blue(color)), colors)


for nn in 1:length(files)
    
    z_values = read(h5open(dir*"$(files[nn])")["zsave"])
    indexEnt = findnearest(z_values, 0)
    crystal_length = read(h5open(dir*"$(files[nn])")["inp/z_end"])
    indexExit = findnearest(z_values, crystal_length*1e3)

    push!(plotsEffic, scatter(x = read(h5open(dir*"$(files[nn])")["z"]) .* 1e3,
                              y = read(h5open(dir*"$(files[nn])")["effic"]) .* 100,
                              name= files[nn],
                              line =
                                  attr(color = RGB(pcolors[nn]...) )
                              )
          )

    push!(plotsField, scatter(x = read(h5open(dir*"$(files[nn])")["t"]) .* 1e-12,
                              y=read(h5open(dir*"$(files[nn])")["$(indexExit)/ETHz"]) .* 1e-5 .+ 1*(15 - nn),
                              name=files[nn],
                              line =
                                  attr(color = RGB(pcolors[nn]...) )
                              )
          )

    push!(plotsSpect, scatter(x = read(h5open(dir*"$(files[nn])")["nu"]) .* 1e-12,
                              y= read(h5open(dir*"$(files[nn])")["$(indexExit)/ATHz"]),
                              name=files[nn],
                              line =
                                  attr(color = RGB(pcolors[nn]...) )
                              )
          )

    push!(plotsPumpEnt, scatter(x = read(h5open(dir*"$(files[nn])")["t"]) .* 1e12,
                                y= read(h5open(dir*"$(files[nn])")["$(indexEnt)/Eop"]) .* 1e-13,
                                name=files[nn],
                                line =
                                    attr(color = RGB(pcolors[nn]...) )
                                )

          )
    
    push!(plotsPumpExit, scatter(x = read(h5open(dir*"$(files[nn])")["t"]) .* 1e12,
                                 y= read(h5open(dir*"$(files[nn])")["$(indexExit)/Eop"]) .* 1e-13,
                                 name=files[nn],
                                 line =
                                     attr(color = RGB(pcolors[nn]...) )
                                 )
          )
    
    push!(plotsPumpSpect, scatter(x = read(h5open(dir*"$(files[nn])")["nu"]) .* 1e-12,
                                  y= read(h5open(dir*"$(files[nn])")["$(indexExit)/Aop"]),
                                  name=files[nn],
                                  line =
                                      attr(color = RGB(pcolors[nn]...) )
                                  )
          )
    
end                             


# PLOTS 
display(plot(Plot([plotsEffic...], merge(lout_general, lout_effic))))

display(plot(Plot([plotsField...], merge(lout_general, lout_thz))))

display(plot(Plot([plotsSpect...], merge(lout_general, lout_spectr))))

display(plot(Plot([plotsPumpEnt...], merge(lout_general, lout_pmp))))

display(plot(Plot([plotsPumpExit...], merge(lout_general, lout_pmp))))

display(plot(Plot([plotsPumpSpect...], merge(lout_general, lout_spectr))))
=#
##############################################################################################################
        


# TO PLOT ETALONS THICKNESSES AS A FUNCTION OF THE THZ FREQUENCIES
#=

frequencies = (0.1e12:1e10:7.5e12)

etalonThicknesses = 3e8 /2 ./ frequencies

λ_pump = 1.7e-6

cry_dict = Dict(0=>"LN", 2=>"ZnTe", 3=>"GaP", 4=>"GaAs", 7=>"ZnSe")

crystals = [2, 3, 4]

plots_domainPeriod = []


for cry in crystals
    domainPeriods = domainPeriod.(frequencies, λ_pump, 300, cry) .* 1e3
    push!(plots_domainPeriod, scatter(x = frequencies .* 1e-12, y = domainPeriods, name= "$(cry_dict[cry])", yaxis= "y1"))
end

display(plot([plots_domainPeriod...],
             Layout(xaxis_title= "Frequency (THz)",
                    yaxis_title = "Domain Period (mm)")))
=#
#=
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
    # title = "Etalon Thickness and Domain Period vs Frequency - GaAs",
    xaxis = attr(
        title = "Frequency (THz)"
    ),
    yaxis = attr(
        title = "Domain Period (mm)",
        titlefont = attr(color = "blue"),
        tickfont = attr(color = "blue")
    )) #,
#=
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
=#
# Create the plot
plot([trace1], layout)
# plot([trace1, trace2, trace3, trace4, trace5], layout)
=#
########################################################################################
