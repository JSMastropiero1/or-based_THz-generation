# Setting Parameters

#= function setInput()::userInputs
  lambda0 = 2.35e-6
  tau = 0.1e-12
  I0 = 20e13
  dz = 5e-6
  nu0 = 0.5e12
  z_end = 2e-3
  DB_name = "DB-20GW-HJ-PARAMS-4"
  differential_equation = 3 # 4 = multiphoton, 2 = shg, 1 = n2
  cry = 3
  T = 300
  N = 4e4
  MPAorder = 4
  return userInputs(lambda0=lambda0, tau=tau, I0=I0, dz=dz, nu0=nu0, z_end=z_end, DB_Name=DB_name, DifferentialEquationSum=differential_equation, cry=cry, T=T, N=N, MPAorder=MPAorder)
end =#

@kwdef struct userInputs
  lambda0::Float64 = 1.8e-6
  tau::Float64 = 80e-15
  chirped::Float64 = 1e-15 # 550e-15
  multipulse_technique::Int = 0 # 0 - no; 1 - chirp and delay; 2 - pulse burst; 3 - GT-interferometer; 4 - pulse seq with gaussian distr (value of chirped is the fwhm of shape); 5 - Beating with two or more Quasi-CW lines
  GT_second:: Int = 0 # 0 - one GT, 1 - two GT
  GT_second_time_delay::Float64 = 2 # if GT_second_time_delay>=1, it means that the second GT's length is GT_second_time_delay times longer then the first one
  GT_time_delay::Float64 = 0 # if this number is zero, the program calculates it from nu0
  multipulse_number::Int = 2 # for mptechnique = 2 it's the number of pulses & for  mptechnique = 5 it's the number of lines/freqs used for beating
  multipulse_frequence::Float64 = 2.5e12 # also taken into account if mptechnique = 5 -- if 0 - then it uses the nu0 frequency as input.
  periodic_poled::Int = 1 # 0 - no; 1 - yes 
  period_length ::Float64 = 0.0007715548537482634 # if period_length = 0, the program calculates the period length from nu0
  TPFP:: Int = 0 #1 - yes 0 - no
  I0::Float64 = 1e13 # 
  Intcorrection::Int = 1 #0 - I0 is the FL intensity; 1 - I0 is the chirped intensity  -- It is also used for beating scaling.
  IntGTcorrection::Int = 0 #1 - I0 is the intensity of the highest peak ; 0 - I0 is the intensity of the one-pulse
  dz::Float64 = 5e-6 # 5e-6
  nu0::Float64 = 2.5e12 #80 um -> 0.7 THz ->700nm
  z_end::Float64 =  0.0007715548537482634*25
  DB_Name::String = "./results/manuscript/GaAs/2.5-THz/gaussian-tl/"
  DifferentialEquationSum::Int = 0
  cry::Int = 4 # 0=LN, 2=ZnTe, 3=GaP, 4=GaAs, 7=ZnSe
  T::Float64 = 300
  N::Int= 8e4
  MPAorder::Int = 3
    model_MPA = 1 # 1 -- yes; 0 -- no
    # model_FCA = 1 # 1 -- yes; 0 -- no
    model_SPM = 1 # 1 -- yes; 0 -- no
    model_GVD = 1 # 1 -- yes; 0 -- no
end
