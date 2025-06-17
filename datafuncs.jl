include("typedefs.jl")

function printInputs2Console(inp::userInputs)
  outstring = "Input parameters:\n"
  outstring *= "Pump wavelength: $(inp.lambda0*1e6) μm\n"
  outstring *= "Pump duration (FWHM): $(inp.tau*1e12) ps\n"
  outstring *= "Peak intensity: $(inp.I0*1e-13) GW/cm^2\n"
  outstring *= "Terahertz frequency: $(inp.nu0*1e-12) THz\n"
  # outstring *= "Tilt angle: $(rad2deg(inp.gamma))\n" 
  outstring *= "Crystal length: $(inp.z_end*1e3) mm\n"
  matchoice = inp.cry
  if matchoice == 3
    material = "GaP"
  elseif matchoice == 4
    material = "GaAs"
  elseif matchoice == 0
    material = "LN"
  elseif matchoice == 2
    material = "ZnTe"
  else
    error("Crystal not found!")
  end
  outstring *= "Crystal material: $(material)\n"
  outstring *= "Temperature: $(inp.T) K\n\n"

  outstring *= "Run parameters:\n"
  outstring *= "Multi-photon absoption order: $(inp.MPAorder)\n"
  outstring *= "File name/path: $(inp.DB_Name)\n"
  outstring *= "Dif. Eq. step: $(inp.dz*1e6) μm\n"
  outstring *= "Number of recorded points: $(inp.N) \n\n"

  outstring *= "Start calculation with runcalc()\n"
  print(outstring)
  return nothing
end

#=
function printInputs2Console(inp::userInputs)
  outstring = "Bemeneti paraméterek:\n"
  outstring *= "Központi hullámhossz: $(inp.lambda0*1e6) μm\n"
  outstring *= "Intenzitás félértékszélesség: $(inp.tau*1e12) ps\n"
  outstring *= "Csúcsintenzitás: $(inp.I0*1e-13) GW/cm^2\n"
  outstring *= "Sebességillesztési frekvencia: $(inp.nu0*1e-12) THz\n"
  outstring *= "Kristály teljes hossza: $(inp.z_end*1e3) mm\n"
  if inp.cry == 3
    material = "GaP"
  elseif inp.cry == 4
    material = "GaAs"
  elseif inp.cry == 0
    material = "LN"
  else
    error("Ismeretlen kristály anyag")
  end
  outstring *= "Kristály anyaga: $(material)\n"
  outstring *= "Hőmérséklet: $(inp.T) K\n\n"
  
  outstring *= "Futtatási paraméterek:\n"
  outstring *= "Többfotonos abszorpció rendje: $(inp.MPAorder)\n"
include("typedefs.jl")

function printInputs2Console(inp::userInputs)
  outstring = "Bemeneti paraméterek:\n"
  outstring *= "Központi hullámhossz: $(inp.lambda0*1e6) μm\n"
  outstring *= "Intenzitás félértékszélesség: $(inp.tau*1e12) ps\n"
  outstring *= "Csúcsintenzitás: $(inp.I0*1e-13) GW/cm^2\n"
  outstring *= "Sebességillesztési frekvencia: $(inp.nu0*1e-12) THz\n"
  outstring *= "Kristály teljes hossza: $(inp.z_end*1e3) mm\n"
  if inp.cry == 3
    material = "GaP"
  elseif inp.cry == 4
    material = "GaAs"
  elseif inp.cry == 0
    material = "LN"
  else
    error("Ismeretlen kristály anyag")
  end
  outstring *= "Kristály anyaga: $(material)\n"
  outstring *= "Hőmérséklet: $(inp.T) K\n\n"
  
  outstring *= "Futtatási paraméterek:\n"
  outstring *= "Többfotonos abszorpció rendje: $(inp.MPAorder)\n"
  outstring *= "Adatbázis neve: \"$(inp.DB_Name)\"\n"
  outstring *= "Térbeli lépésköz: $(inp.dz)\n"
  outstring *= "Felvett adatpontok száma: $(inp.N)\n\n"

  outstring*= "Számolás indítása a runcalc() függvényhívással"
  print(outstring)
  return nothing
end
  outstring *= "Adatbázis neve: \"$(inp.DB_Name)\"\n"
  outstring *= "Térbeli lépésköz: $(inp.dz)\n"
  outstring *= "Felvett adatpontok száma: $(inp.N)\n\n"

  outstring*= "Számolás indítása a runcalc() függvényhívással"
  print(outstring)
  return nothing
end
=#
