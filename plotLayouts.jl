using PlotlyJS


fontSize = 14

lout_general = Layout(xaxis=attr(mirror="all", ticks="inside", linecolor=:black, showgrid=false, zeroline=false),
                      yaxis=attr(mirror="all", ticks="inside", linecolor=:black, showgrid=false, zeroline=false),
                      font=attr(size= fontSize, color="Black"),
                      plot_bgcolor=:white)

lout_effic = Layout(yaxis=attr(title="Efficiency (%)"), xaxis=attr(title="Crystal length (mm)"))
                    # legend = attr(x = 0, y = 1, xanchor = "left", yanchor= "top", font = attr(size = fontSize)) )
lout_freecarr = Layout(yaxis=attr(title="Number of free carriers"), xaxis=attr(title="Crystal length (mm)"))
lout_spectr = Layout(yaxis=attr(title="Spectral amplitude"), xaxis=attr(title="Frequency (THz)"))

lout_thz = Layout(yaxis=attr(title="Field amplitude (kV/cm)"), xaxis=attr(title="Time (ps)"))
lout_pmp = Layout(yaxis=attr(title="Intensity (GW/cm^2)"), xaxis=attr(title="Time (ps)"))
