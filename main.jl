using Symbolics
using FFTW
using DSP
using Base.Threads
using HDF5
using Waveforms

include("fuggvenyek.jl")
include("typedefs.jl")
include("input.jl")
include("datafuncs.jl")

function runcalc(inputs::userInputs = userInputs())
#  inputs = userInputs()
  natConsts = naturalConstants()
  cry = inputs.cry
  T = inputs.T
  c = natConsts.c0
  lambda0 = inputs.lambda0
  N::Int = inputs.N # 4e4 by default
  tau = inputs.tau
  I0 = inputs.I0
  khi_eff = 2 * deffTHz(cry)
  e0 = natConsts.e0
  nu0 = inputs.nu0
  dz = inputs.dz
  z_vegso = inputs.z_end
  z = 0:dz:z_vegso
  saveInterval = 1.0e-4
  zsave = 0:saveInterval:z_vegso
  omega0 = 2 * pi * c / lambda0
  MPAorder = inputs.MPAorder
  inputs.model_MPA == 1 ? βn = betaN(cry,MPAorder) : βn = 0

  elochirp = 0 * 1 * z_vegso / 2

  omegaMAX = 1.2 * omega0 # default = 1.2

  dt = 2 * pi / omegaMAX
  t = (0:N-1) * dt
  t = t .- t[end] / 2

  domega = omegaMAX / N
  dnu = domega / 2 / pi

  omega = (0:N-1) * domega
  nu = omega / 2 / pi


  lambda = 2 * pi * c ./ omega
  lambda[1] = lambda[2] # 'cause omega[1] = 0
  ngp0 = ngp(lambda0, T, cry)
  np0 = neo(lambda0, T, cry)
  ngpSH = ngp(lambda0 / 2, T, cry)
  npSH = neo(lambda0 / 2, T, cry)

    #=
    if cry == 2
        nTHz_aux = nTHzo(2 * pi * nu0, T, cry)
        nTHz = nTHz_aux[1]
    else
        nTHz = nTHzo(2 * pi * nu0, T, cry)
    end
    =#
    nTHz = nTHzo(2 * pi * nu0, T, cry)

    
  if inputs.TPFP == 1 
    gamma = acos.(ngp0 / nTHz)
  else
    gamma = 0
  end;

  if inputs.periodic_poled == 1
    if inputs.period_length == 0
      Lambda = c/nu0/abs(nTHz-ngp0)
    else
      Lambda = inputs.period_length
    end
    if 10*dz>Lambda
      dz =Lambda/10;
      LI = 10;
    else
        dz = Lambda/round(Lambda/dz);
      LI = trunc(Lambda/dz/2);
    end
  else
    LI = length(z)+1
  end
  khiarray = zeros(Float64,length(z))
  for ii in 1:length(z)
    khiarray[ii] = (-1)^(trunc(ii/LI))*khi_eff
  end
#=      
    if inputs.periodic_poled == 1
        if inputs.period_length == 0
            Λ_crystal = 3e8 / nu0 / abs(nTHz - ngp0)
        else
            Λ_crystal = inputs.period_length
        end
    else
        Λ_crystal = z_vegso + 0.1
    end
    khiarray = khi_eff_QPM.(cry, z, Λ_crystal)
=#  
  if inputs.chirped>inputs.tau
    GDD = inputs.tau^2/(4*log(2))*sqrt(inputs.chirped^2/inputs.tau^2-1)
  else
    GDD = 0
  end
  
  n_omega = neo.(lambda, T, cry)
    k_OMEGA = real.(omega .* nTHzo.(omega, T, cry) ./ c)
    k_OMEGA[1] = k_OMEGA[2]
    k_OMEGA0 = real.(omega .* nTHzo(2 * pi * nu0, T, cry) ./ c)
    k_OMEGA0[1] = k_OMEGA0[2]
    
  ddk_omega = -ngp0 .^ 2 / omega0 / c / np0 * tan(gamma)^2
  inputs.model_GVD == 1 ? k_omega = real(1 / cos(gamma) .* (omega .* n_omega / c + 1 * (omega .- omega0) .^ 2 / 2 .* ddk_omega)) : k_omega = @. (
    neo(lambda0, T, cry) * omega0 / c .+ ngp0/c .* (omega .- omega0))
  ddk_omegaSH = -ngpSH .^ 2 / omega0 / 2 / c / npSH * tan(gamma)^2
  k_omegaSH = real(1 / cos(gamma) .* (omega .* n_omega / c + 1 * (omega .- 2 * omega0) .^ 2 / 2 .* ddk_omegaSH))
  k_omega0 = real.(1 ./ cos(gamma) .* (omega .* ngp0 / c))
  if cry == 0 || cry == 4 || cry == 3
    k_omega[k_omega.<1e6] .= 1e6
  end

  if inputs.multipulse_technique == 0    
    if inputs.Intcorrection == 1
      I0 = I0*sqrt(inputs.tau^4+(4*log(2)*GDD)^2)/inputs.tau^2
    end
    A0t = sqrt(2 * I0 / neo(lambda0, T, cry) / e0 / c)
    Aot = A0t .* exp.(-2 * log(2) .* t .^ 2 / tau^2) .* exp.(1im * omega0 * t)
     Aop = fft(Aot) .* exp.( 1im * GDD / 2 * (omega .- omega0) .^ 2) * dt / 2 / pi
  elseif inputs.multipulse_technique == 1
    if inputs.Intcorrection == 1 # Chirp and delay
      I0 = I0*sqrt(inputs.tau^4+(4*log(2)*GDD)^2)/inputs.tau^2
    end
    A0t = sqrt(2 * I0 / neo(lambda0, T, cry) / e0 / c)
      alpha = 1/(2*GDD+inputs.tau^4/(8*log(2)^2*GDD))
      if inputs.multipulse_frequence != 0
          GD = 2*pi*inputs.multipulse_frequence/2/alpha
      else
          GD = 2*pi*nu0/2/alpha
      end
    Aot = A0t * exp.(-2 * log(2) * t .^ 2 / tau^2) .* exp.(1im * omega0 * t)/2    
    Aop = fft(Aot) .* exp.(1 * 1im * GD / 2 * (omega .- omega0) + 1 * 1im * GDD / 2 * (omega .- omega0) .^ 2) * dt / 2 / pi .+
    fft(Aot) .* exp.(-1im*GD/2 .* (omega .- omega0) + 1im*GDD/2 .* (omega .- omega0) .^ 2) * dt / 2 / pi
  elseif inputs.multipulse_technique == 2 # Burst of pulses
    Aot = zeros(size(t))
    A0t = sqrt(2 * I0 / neo(lambda0, T, cry) / e0 / c)
    T_d = inputs.multipulse_number/nu0
    for ii in 1:inputs.multipulse_number      
      Aot = Aot .+ A0t * exp.(-2 * log(2) * (t .- T_d/2 .+ ii/nu0) .^ 2 / tau^2) .* exp.(1im * omega0 .* (t .- T_d/2 .+ ii/nu0))
    end
    Aop = fft(Aot) .* exp.(1im * (k_omega - k_omega0) * elochirp) * dt / 2 / pi
  
  elseif inputs.multipulse_technique == 3 # GT Interferometry 
    if inputs.Intcorrection == 1
      I0 = I0*sqrt(inputs.tau^4+(4*log(2)*GDD)^2)/inputs.tau^2
    end
    A0t = sqrt(2 * I0 / neo(lambda0, T, cry) / e0 / c)
    Aot = A0t * exp.(-2 * log(2) .* t .^ 2 ./ tau^2) .* exp.(1im * omega0 .* t)
    Aop = fft(Aot) .* exp.( 1im * GDD / 2 * (omega .- omega0) .^ 2) * dt / 2 / pi  
    R = 0.38
    GTT = sqrt(1-R)
    GTR = sqrt(R)
    k_GT = omega./c
    if inputs.GT_time_delay == 0
      L_GT = 1*c/nu0
    else
      L_GT = c*inputs.GT_time_delay
    end
    LG0 = L_GT
    A_bent = Aop .*GTT
    Aop = Aop .* GTR    
    for ii in 2 : 7
      A_bent = A_bent.*exp.(-1im*k_GT*L_GT)
      if ii>2
        A_bent = -A_bent
      end
      Aop = Aop .+ A_bent .* GTT
      A_bent = A_bent .* GTR      
    end
    if inputs.GT_second == 1
      if inputs.GT_second_time_delay<1
        L_GT = c*inputs.GT_second_time_delay+0.39*lambda0  
      else
        L_GT = L_GT*inputs.GT_second_time_delay+0.39.*lambda0
      end
      A_bent = Aop.*GTT
      Aop = Aop .* GTR      
    for ii in 2 : 7
      A_bent = A_bent.*exp.(-1im*k_GT*L_GT)
      if ii>2
        A_bent = -A_bent
      end
      Aop = Aop .+ A_bent .* GTT
      A_bent = A_bent .* GTR      
    end

    #3rd GT
    L_GT = 3*LG0+0.17*lambda0
    A_bent = Aop.*GTT
      Aop = Aop .* GTR     
    for ii in 2 : 7
      A_bent = A_bent.*exp.(-1im*k_GT*L_GT)
      if ii>2
        A_bent = -A_bent
      end
      Aop = Aop .+ A_bent .* GTT
      A_bent = A_bent .* GTR      
    end

    #Aop = Aop ./ GTR
    #if inputs.IntGTcorrection == 1      
    #end
    end
    if inputs.IntGTcorrection == 1
      Iop = real.(np0 * e0 * c / 2 * abs.(ifft(Aop) * omegaMAX) .^ 2)
      Aop = sqrt(I0/maximum(Iop)).*Aop
    end

  elseif inputs.multipulse_technique == 4 # Pulse Sequence with Gaussian distortion
      Aot = zeros(size(t))
      A0t = sqrt(2 * I0 / neo(lambda0, T, cry) / e0 / c)      
      pulse_number = round(2*(inputs.chirped/tau))
      T_d = pulse_number/inputs.multipulse_frequence
      #for ii in 1:pulse_number      
      #  Aot = Aot .+ A0t * exp.(-2 * log(2) * (t .- T_d/2 .+ ii/inputs.multipulse_frequence) .^ 2 / tau^2) .* exp.(1im * omega0 .* (t .- T_d/2 .+ ii/inputs.multipulse_frequence))
      #end
      #  Aot = Aot .* exp.(-2* log(2)* t.^2/inputs.chirped^2)
      Aot = 0.5*A0t*exp.(-2*log(2)*t.^2 ./ inputs.chirped^2) .* exp.(1im *(omega0-pi*inputs.multipulse_frequence) .* t) .+ 
            0.5*A0t*exp.(-2*log(2)*t.^2 ./ inputs.chirped^2) .* exp.(1im *(omega0+pi*inputs.multipulse_frequence) .* t)
      Aop = fft(Aot) .* exp.(1im * (k_omega - k_omega0) * elochirp) * dt / 2 / pi

  elseif inputs.multipulse_technique == 5 # Beating two Quasi-CW lines
      Aot = zeros(size(t))
      A0t = sqrt(2 * I0 / neo(lambda0, T, cry) / e0 / c)
      δω::Float64 = 0
      
      if inputs.multipulse_frequence == 0
          δω = 2*pi*nu0
      else
          δω = 2*pi*inputs.multipulse_frequence
      end    
      for ii in 1:inputs.multipulse_number
          Aot = @. Aot + A0t * exp(-2*log(2) * t^2 / tau^2 ) * exp(1im* (omega0 + (ii - (inputs.multipulse_number+1)/2)*δω) * t )
      end

      if inputs.Intcorrection == 1
          I_peak = e0 * c * neo(lambda0,T,cry) * maximum(abs2, Aot) / 2
          Aot = sqrt(I0/I_peak) .* Aot
      end
      
      # Aot = A0t .* Aot
      Aop = fft(Aot) .* exp.(1im .* (k_omega .- k_omega0) .* elochirp) .* dt/2/pi # 

      # plot_beating = scatter(x = t.* 1e12, y = real.(Aot .* 1e-5), line = attr(color = "blue"))

      # println(Aot)             
      # display(Plot(plot_beating, merge(lout_general, lout_thz)))
  end

  
  ATHz = zeros(size(Aop))
    ASH = zeros(size(Aop))
    
  pF = sum(abs.(Aop) .^ 2) * np0


  FA = 2 * nTHz ./ (1 + nTHz) # Fresnel Field transmission coeffient for air-crystal interface
    FI = FA .^2

    # Differential equations
    A_komp::differentialEqInputs = differentialEqInputs(Aop=Aop, ATHz=ATHz, cumulativePhase=zeros(N), Nc=0) 
  # A_komp::LNeqInputs = LNeqInputs(Aop=Aop, ATHz=ATHz)
    # A_komp::COdifferentialEqInputs = COdifferentialEqInputs(Aop = Aop, ATHz = ATHz, ASH = ASH)


    ATHz = A_komp.ATHz
    Aop = A_komp.Aop

  effic = zeros(size(z))
  efficSH = zeros(size(effic))
  inputs.model_SPM == 1 ? n2 = n2value(cry) : n2 = 0
    
    RTC = runTimeConstants(gamma=gamma, khi_eff=khi_eff, deff=deffTHz(cry), n2=n2,
    omega=omega,
    omega0=omega0, domega=domega, k_omega=k_omega,
                           k_OMEGA=k_OMEGA, k_omegaSH=k_omegaSH, dnu=dnu, pumpRefInd=np0, NN=N, dt=dt, betaN= βn)

  misc = miscInput(NC=natConsts, IN=inputs, RTC=RTC)
  NcArray = zeros(length(z))
  FID = h5open(inputs.DB_Name, "w")
  saveCounter::Int = 1
  epsilon = 1e-3

  for ii in eachindex(z)[2:end]
    #RTC.khi_eff = khiarray[ii]
      #misc.RTC = RTC
      A_komp = RK4_M(diffegy_conv, dz, z[ii], khiarray[ii], A_komp, misc)
      effic[ii] = sum(abs.(A_komp.ATHz) .^ 2 .* FI) / pF
      NcArray[ii] = A_komp.Nc
    # if zsave[saveCounter] == z[ii-1] || ii == length(z)
    if (saveCounter <= length(zsave) && (zsave[saveCounter]- z[ii-1])/z[ii-1] < epsilon) || ii == length(z)
    # if (saveCounter <= length(zsave) && zsave[saveCounter] == z[ii-1]) || ii == length(z)
      ATHz = A_komp.ATHz
      Aop = A_komp.Aop
      kdz = RTC.k_OMEGA .* z[ii]
      Iop = real.(np0 * e0 * c / 2 * abs.((ifft(Aop .* exp.(-1im * (k_omega - k_omega0) * z[ii]))) * omegaMAX) .^ 2)
      ETHz = real.((ifft(FA .* ATHz .* exp.(-1im * ((-k_OMEGA0) * z[ii] .+ kdz))))) * omegaMAX
      DataBaseWriter(FID, saveCounter, Aop, Iop, ATHz, ETHz)
      saveCounter += 1
    end
    print("$(ii) / $(length(z)) \r")
    flush(stdout)
  end
  DataBaseEnder(FID, z, t, nu, effic, NcArray, inputs, zsave, gamma)
  close(FID)

  #display(plot(z, effic))
  println("Simulation done!")
  return nothing
end

printInputs2Console(userInputs())
