include("typedefs.jl")
using Waveforms

function deffTHz(cry)
  if cry == 0 # LN
    deff_ = 168e-12
  elseif cry == 2 # ZnTe
    deff_ = 68.5e-12 # from Hebling et. al. 2008 https://doi.org/10.1364/JOSAB.25.0000B6
  elseif cry == 3 # GaP
    deff_ = 24.8e-12 #/5.33333*5.068
  elseif cry == 4 # GaAs
    deff_ = 2 / sqrt(3) * 86.5e-12 #2023-08-04
  elseif cry == 7 # ZnSe
    deff_ = 0
  end
  return deff_
end

function khi_eff_QPM(cry, z, Λ)
    khi_eff_QPM_ = 2 * deffTHz(cry) * squarewave1.(z/Λ)
    return khi_eff_QPM_
end
    
function neo(lambda, T, cry)
  if cry == 4 #GaAs Skauli et al. 2003 0.97-17 um
    l = lambda * 1e6
    a0 = 4.372514
    a = [5.466742 0.0242996 1.957522]
    b = [0.4431307 0.8746453 36.9166]

    n = real.(sqrt.(Complex.(a0 .+ 1 .+ a[1] * l .^ 2 ./ (l .^ 2 .- b[1]^2) + a[2] * l .^ 2 ./ (l .^ 2 .- b[2]^2) + a[3] * l .^ 2 ./ (l .^ 2 .- b[3]^2))))

  elseif cry == 3
    l = lambda * 1e6
    a1 = 1.39
    a2 = 0.172
    b1 = 4.131
    b2 = 0.234
    c1 = 2.57
    c2 = 0.345
    d1 = 2.056
    d2 = 27.52

    n = @. sqrt(complex(1 + a1 * l .^ 2 ./ (l .^ 2 - a2^2) + b1 * l .^ 2 ./ (l .^ 2 - b2^2) + c1 * l .^ 2 ./ (l .^ 2 - c2^2) + d1 * l .^ 2 ./ (l .^ 2 - d2^2)))

  elseif cry == 0
    l = lambda .* 1e6
    n = real.(sqrt.(Complex.((2.6734 .* l .^ 2) ./ (l .^ 2 .- 0.01764) .+ (1.229 .* l .^ 2) ./ (l .^ 2 .- 0.05914) .+ (12.614 .* l .^ 2) ./ (l .^ 2 .- 474.6) .+ 1)))
  elseif cry == 2
    #=
    hbar = 6.582119569e−16
    ν = 3e8 ./ lambda
    # if (hbar * 2*pi*ν[j]) < 2.3 # Paper provides refractive index value below threshold
    e0 = 2.28
    e0delta = 3.2
    a0 = 17.8
    b0 = 1.5
    Γ = 0.18
      
    hw = hbar .* 2*pi*ν
        
    χ0  = (hw .+ 1im * Γ) ./ e0
    χs0 = (hw .+ 1im * Γ) ./ e0delta
    fχ0  = (2 .- sqrt.(1 .+ χ0) .- sqrt.(1 .- χ0)) ./ χ0.^2
    fχs0 = (2 .- sqrt.(1 .+ χs0) .- sqrt.(1 .- χs0)) ./ χs0.^2

    n = real.( ( a0 * (fχ0 .+ 0.5 * (e0 / e0delta)^(1.5) .* fχs0) .+ b0 ).^0.5)
     #    else
     #        l = lambda[j] * 1e6
     #        n[j] = real.(sqrt.(4.27 .+ 3.01 .* l.^2 ./ (l.^2 .- 0.142)))
     #    end
     # end
    # omega = 2*pi*3e8 ./ lambda
    # n = real.(sqrt.(er.(omega, T, cry)))
    =#
    # lambda1 = lambda *1e6
    #   n = @. real( sqrt( complex( 4.27 + 3.01*lambda1^2/ (lambda1^2 -0.142) ) ) )
      lambda1 = lambda .* 1e6
      n = @. real( sqrt( complex(9.92 + (0.42530)/(lambda1^2 - 0.37766^2) + (2.63580)/(lambda1^2 - 56.5^2 + 1im) ) ) )
      # I slightly modified the formula to avoid divergence
  end
    return n
end

function ngp(lambda, T, cry)::Float64
    # lambda1 = lambda * 1e6      #
  # ng::Float64 = 1.
  if cry == 4
    @variables l
    lambda1 = lambda * 1e6

    a0 = 4.372514
    a = [5.466742 0.0242996 1.957522]
    b = [0.4431307 0.8746453 36.9166]

    n0 = real.(sqrt.(a0 + 1 + a[(1)] * l .^ 2 ./ (l .^ 2 - b[(1)]^2) + a[(2)] * l .^ 2 ./ (l .^ 2 - b[(2)]^2) + a[(3)] * l .^ 2 ./ (l .^ 2 - b[(3)]^2)))

    a = n0 - l * Symbolics.derivative(n0, l)
    #l = lambda1;
    ng = Symbolics.value(substitute(a, l => lambda1))
  elseif cry == 3
    @variables l
    lambda1 = lambda * 1e6
    a1 = 1.39
    a2 = 0.172
    b1 = 4.131
    b2 = 0.234
    c1 = 2.57
    c2 = 0.345
    d1 = 2.056
    d2 = 27.52

    n0 = sqrt(1 + a1 * l .^ 2 ./ (l .^ 2 - a2^2) + b1 * l .^ 2 ./ (l .^ 2 - b2^2) + c1 * l .^ 2 ./ (l .^ 2 - c2^2) + d1 * l .^ 2 ./ (l .^ 2 - d2^2))


    a = n0 - l * Symbolics.derivative(n0, l)
    #l = lambda1
    ng = Symbolics.value(substitute(a, l => lambda1))
      # LN
  elseif cry == 0
    @variables l
    lambda1 = lambda .* 1e6
    n0 = sqrt.((2.6734 .* l .^ 2) ./ (l .^ 2 .- 0.01764) .+ (1.229 .* l .^ 2) ./ (l .^ 2 .- 0.05914) .+ (12.614 .* l .^ 2) ./ (l .^ 2 .- 474.6) .+ 1)
    a = n0 - l * Symbolics.derivative(n0, l)
    #l = lambda1
    ng = Symbolics.value(substitute(a, l => lambda1))
      # ZnTe
  elseif cry == 2
    #
    #=
    hbar = 6.582119569e−16
    omega = 2*pi*3e8/lambda
    if (hbar * omega) < 2.3 # Paper provides refractive index value below threshold
        n = refIndex_ZnTe(omega)
        dndω = dfridr(refIndex_ZnTe, omega, 1.99/hbar)

        ng = n + omega*dndω
     else
    =#
      @variables l
      lambda1 = lambda .* 1e6
      # n0 = sqrt.( 4.27 .+ 3.01 .* l.^2 ./ (l.^2 .- 0.142) )
      n0 = @. real( sqrt( complex(9.92 + (0.42530)/(lambda1^2 - 0.37766^2) + (2.63580)/((lambda1/56.5)^2 - 1) )))
      a = n0 - l * Symbolics.derivative(n0,l)
      ng = Symbolics.value(substitute(a, l => lambda1))
     # end
  else
      println("Crystal value was not found!\n")
  end
  return ng
end


function nTHzo(omega, T, cry, Nc=0)
  if cry == 4
    nTHz = real.(sqrt.(er(omega, T, cry)))
  elseif cry == 3
    nTHz = real.(sqrt.(complex.(er(omega, T, cry, Nc))))
  elseif cry == 0 #Buzády 2020 => 300 K
    nu = omega ./ 2 ./ pi
    A = 4.90
    B = 2.07e-2 .* 1e12 .^ -2
    C = 2.82e-3 .* 1e12 .^ -4
    nTHz = A .+ B .* nu .^ 2 .+ C .* nu .^ 4
  else cry == 2
      hbar = 6.582119569e−16
      nTHz = Vector{Float64}(undef, length(omega))
      @inbounds for i in eachindex(omega)
          if (omega[i])< (2*pi*2.2e12)
              ϵ_inf = 6.2
              ϵ0 = 8.3
              δ = 0.075
              N = 2.4
              λ_I = 56.5e-6
              ω_I = 2*pi*3e8 / λ_I
              Ω = omega[i] / ω_I
              ϵ1 = ϵ_inf + (ϵ0 - ϵ_inf)*(1 - Ω^2) / ((1-Ω^2)^2 + δ^2*Ω^2)
              ϵ2 = (ϵ0 - ϵ_inf)*δ*Ω / ((1-Ω^2)^2 + δ^2*Ω^2)
              nTHz[i] = sqrt( ( ϵ1 + sqrt(ϵ1^2 + ϵ2^2)) /2)
          else
              ϵ_inf = 6.2
              ϵ0 = 8.3
              δ = 0.075
              N = 2.4
              λ_I = 56.5e-6
              ω_I = 2*pi*3e8 / λ_I
              Ω = omega[i] / ω_I
              ϵ1 = ϵ_inf + (ϵ0 - ϵ_inf)*(1 - Ω^2) / ((1-Ω^2)^2 + δ^2*Ω^2)
              ϵ2 = (ϵ0 - ϵ_inf)*δ*Ω / ((1-Ω^2)^2 + δ^2*Ω^2)
              nTHz[i] = sqrt( ( ϵ1 + sqrt(ϵ1^2 + ϵ2^2)) /2)
          end
          #=
          if (omega[i]) < (2*pi*3.5e12)
              Ω_TO = 2*pi*5.32e12
              ϵ_el = 7.44
              ϵ_st = 2.58
              γ = 2*pi*0.025e12
              er_ = ϵ_el + (ϵ_st * Ω_TO^2)/(Ω_TO^2 - omega[i]^2 + 2im * γ * omega[i])
              nTHz[i] = real( sqrt( complex( er_  ) ) )
          else
              ϵ_inf = 6.7
              δ = 0.017
              N = 2.4
              λ_I = 56.5e-6
              ω_I = 2*pi*3e8 / λ_I
              Ω = omega[i] / ω_I
              ϵ1 = ϵ_inf + N*(1 - Ω^2) / ((1-Ω^2)^2 + δ^2*Ω^2)
              ϵ2 = N*δ*Ω / ((1-Ω^2)^2 + δ^2*Ω^2)
              nTHz[i] = sqrt( ( ϵ1 + sqrt(ϵ1^2 + ϵ2^2)) /2)
          end
          =#
      end

      
#   end

          #=
          if ((omega[i]/2/pi*1e-12) > 3) && ( (omega[i]/2/pi*1e-12) < 6.95 )
              nTHz[i] = 3.4161584987949385
          else
              ν_THz = omega[i] ./ 2 ./ pi .* 1e-12
              nTHz[i] = @. real.( sqrt.( complex.( (289.27 - 6*ν_THz^2) / (29.16 - ν_THz^2) ) ) )
          end
      end
          =#
      #=
      hbar = 6.582119569e−16
      nTHz = Vector{Float64}(undef, length(omega))
      @inbounds for i in eachindex(omega)

    # if (hbar * 2*pi*ν[j]) < 2.3 # Paper provides refractive index value below threshold
          if (omega[i]*hbar) < 0.012407003088000001 # 3 THz wave energy in eV
              ν_THz = omega[i] / 2 / pi * 1e-12
              nTHz[i] = @. real.( sqrt.( complex.( (289.27 - 6*ν_THz^2) / (29.16 - ν_THz^2) ) ) )
          # elseif (omega[i]*hbar) < 2.3
          else
              e0 = 2.28
              e0delta = 3.2
              a0 = 17.8
              b0 = 1.5
              Γ = 0.18
              hw = hbar .* omega[i]
              
              χ0  = (hw .+ 1im * Γ) ./ e0
              χs0 = (hw .+ 1im * Γ) ./ e0delta
              fχ0  = (2 .- sqrt.(1 .+ χ0) .- sqrt.(1 .- χ0)) ./ χ0.^2
              fχs0 = (2 .- sqrt.(1 .+ χs0) .- sqrt.(1 .- χs0)) ./ χs0.^2

              nTHz[i] = real.( sqrt.( complex.( a0 .* (fχ0 .+ 0.5 * (e0 / e0delta)^(1.5) .* fχs0) .+ b0 ) ) )
          # else
          #     nTHz[i] = @. real( sqrt( complex( er(omega[i], T, 2))))
          end
      end
      # SCRIPT BELOW IS USING GENERAL EXPRESSION OF THE REF INDEX. HOWEVER, IT DOESN'T WORK PROPERLY FOR VALUES BELOW 2.3 EV
      # hbar = 6.582119569e−16
      # @inbounds for i in eachindex(omega)
      #     if (hbar*omega[i]) > 2.3
      #         nTHz = real.( sqrt.(er(omega[i], T, cry)[i] ) )
      #     else
      #         fTHz = omega[i] ./ 2 / pi * 1e-12 # Frequency in THz units
      #         nTHz = real.( sqrt.( Complex.( (289.27 .- 6 .* fTHz.^2) ./ (26.16 .- fTHz.^2) ) ) )
      #     end
      # end
      =#
  end
    return nTHz
end

function diffegy_conv(z, A_kompozit::differentialEqInputs, khi, misc::miscInput)
  ATHz = A_kompozit.ATHz
  Aop = A_kompozit.Aop
  #  ASH = A_kompozit.ASH
  kdz = A_kompozit.cumulativePhase
  NN = misc.RTC.NN


  At = ifft(Aop .* 2 * pi * misc.RTC.dnu * NN)
  It = misc.NC.e0 / 2 * misc.NC.c0 * misc.RTC.pumpRefInd * abs.(ifft(Aop .* exp.(-1im * (misc.RTC.k_omega) * z) * 2 * pi * misc.RTC.dnu * NN)) .^ 2
    # println("At = $(sum(abs.(At))) \t It = $(sum(abs.(It)))")
            
  Nt = misc.RTC.betaN .* cumsum(It .^ misc.IN.MPAorder) .* misc.RTC.dt / misc.IN.MPAorder / misc.NC.hv / misc.RTC.omega0
    # println("Nt = $(sum(abs.(Nt)))")

  ITHzt = abs.(ifft(ATHz .* exp.(-1im * kdz))) .^ 2
  ITHzt ./= maximum(ITHzt)
  THzint = sum(ITHzt)
    # println("THzint = $(sum(abs.(THzint)))")
    

  THzint > 0 ? Neff = sum(Nt .* ITHzt) ./ THzint : Neff = 0

  dkdz = real.(misc.RTC.omega .* nTHzo(misc.RTC.omega, misc.IN.T, misc.IN.cry, Neff)) / misc.NC.c0
    # println("dkdz = $(sum(abs.(dkdz)))")

  n2pm = fft(1im * misc.NC.e0 * misc.RTC.omega0 * misc.RTC.pumpRefInd * misc.RTC.n2 / 2 * abs.(At) .^ 2 .* At) / misc.RTC.dnu / 2 / pi / NN
    # println("n2pm = $(sum(abs.(n2pm)))")

  mpaPump = fft(misc.RTC.betaN / 2^misc.IN.MPAorder * (misc.NC.e0 * misc.NC.c0 * misc.RTC.pumpRefInd)^(misc.IN.MPAorder - 1) .*
      abs.(At) .^ (2 * misc.IN.MPAorder - 2) .* At) / misc.RTC.dnu / 2 / pi / NN
    # println("mpaPump = $(sum(abs.(mpaPump)))")

  thzAbsorption = aTHzo(misc.RTC.omega, misc.IN.T, misc.IN.cry)
        # println("thzAbsorption = $(sum(abs.(thzAbsorption)))")

  # thzAbsorption = 2 * misc.RTC.omega / misc.NC.c0 .* imag.(sqrt.(complex.(er(misc.RTC.omega, misc.IN.T, misc.IN.cry, Neff)))) #
  thzAbsorption[thzAbsorption.>1e4] .= 1e4

  #t1 = begin
  temp11 = conv(reverse(conj(Aop) .* exp.(1im .* misc.RTC.k_omega .* z)), (Aop .* exp.(-1im * misc.RTC.k_omega .* z)))
  temp11 = ( temp11[NN:end] .* exp.(1im .* kdz) .* (-1im .* khi .* misc.RTC.omega .^ 2 / 2 / misc.NC.c0^2 ./ dkdz) .* misc.RTC.domega
             -1 .* thzAbsorption / 2 .* ATHz )
  temp11[1] = 0
  #  return temp11
  #end
        # println("tamp11 = $(sum(abs.(temp11)))")

  #t2 = begin
  temp21 = conv(reverse(conj(ATHz) .* exp.(1im .* kdz)), Aop .* exp.(-1im .* misc.RTC.k_omega .* z))
  temp21 = temp21[NN:end] .* exp.(1im .* misc.RTC.k_omega .* z)
  temp22 = conv(Aop .* exp.(-1im .* misc.RTC.k_omega .* z), ATHz .* exp.(-1im .* kdz))
  temp22 = temp22[1:NN] .* exp.(1im .* misc.RTC.k_omega .* z)
  temp20 = -mpaPump - n2pm - 1im * khi .* misc.RTC.omega .^ 2 / 2 / misc.NC.c0^2 ./ misc.RTC.k_omega .* (temp21 + temp22) .* misc.RTC.domega #=-n2pm -mpaPump=#
  temp20[1] = 0
        # println("temp02 = $(sum(abs.(temp20)))")
  #= temp23 = conv(reverse(conj(Aop) .* exp.(1im .* misc.RTC.k_omega .* z)), ASH .* exp.(-1im .* misc.RTC.k_omegaSH .* z)) .* misc.RTC.domega
  temp23 = -1 ./ cos(misc.RTC.gamma) .* 1im .* misc.RTC.deff .* misc.RTC.omega .^ 2 / misc.NC.c0^2 ./ misc.RTC.k_omega .* temp23[NN:end] .* exp.(1im .* misc.RTC.k_omega .* z)
  temp24 = temp20 + temp23
  temp24[1] = 0=#
  #    return temp20
  #  end

  #=t3 = @spawn begin
    temp31 = conv(Aop .* exp.(-1im .* misc.RTC.k_omega .* z), Aop .* exp.(-1im .* misc.RTC.k_omega .* z)) * misc.RTC.domega
    temp31 = -1 ./ cos(misc.RTC.gamma) * 1im * misc.RTC.deff .* misc.RTC.omega .^ 2 / 2 / misc.NC.c0^2 ./ misc.RTC.k_omega .* temp31[1:NN] .* exp.(1im .* misc.RTC.k_omegaSH .* z)
    temp31[1] = 0
    return temp31
  end =#
  #wait.([t1, t2])
  return differentialEqInputs(ATHz=temp11, Aop=temp20, Nc=sum(Nt), cumulativePhase=dkdz)
end

#for semiconductor
function diffegy_conv(z, A_kompozit::COdifferentialEqInputs, khi, misc::miscInput)::COdifferentialEqInputs
  ATHz = A_kompozit.ATHz
  Aop = A_kompozit.Aop
  ASH = A_kompozit.ASH
  NN = misc.RTC.NN


  At = ifft(Aop .* 2 * pi * misc.RTC.dnu * NN)

  n2pm = fft(1im * misc.NC.e0 * misc.RTC.omega0 * misc.RTC.pumpRefInd * misc.RTC.n2 / 2 * abs.(At) .^ 2 .* At) / misc.RTC.dnu / 2 / pi / NN

  thzAbsorption = aTHzo(misc.RTC.omega, 300, misc.IN.cry)
  thzAbsorption[thzAbsorption.>1e4] .= 1e4

  #t1 = begin
  temp11 = conv(reverse(conj(Aop) .* exp.(1im .* misc.RTC.k_omega .* z)), (Aop .* exp.(-1im * misc.RTC.k_omega .* z)))
  temp11 = temp11[NN:end] .* exp.(1im .* misc.RTC.k_OMEGA .* z) .* (-1im .* khi .* misc.RTC.omega .^ 2 / 2 / misc.NC.c0^2 ./ misc.RTC.k_OMEGA) .* misc.RTC.domega - 1 .* thzAbsorption / 2 .* ATHz
  temp11[1] = 0
  #  return temp11
  #end

  #t2 = begin
  temp21 = conv(reverse(conj(ATHz) .* exp.(1im .* misc.RTC.k_OMEGA .* z)), Aop .* exp.(-1im .* misc.RTC.k_omega .* z))
  temp21 = temp21[NN:end] .* exp.(1im .* misc.RTC.k_omega .* z)
  temp22 = conv(Aop .* exp.(-1im .* misc.RTC.k_omega .* z), ATHz .* exp.(-1im .* misc.RTC.k_OMEGA .* z))
  temp22 = temp22[1:NN] .* exp.(1im .* misc.RTC.k_omega .* z)
  temp20 = -n2pm - 1im * khi .* misc.RTC.omega .^ 2 / 2 / misc.NC.c0^2 ./ misc.RTC.k_omega .* (temp21 + temp22) .* misc.RTC.domega #=-n2pm -mpaPump=#
  temp20[1] = 0
  temp23 = conv(reverse(conj(Aop) .* exp.(1im .* misc.RTC.k_omega .* z)), ASH .* exp.(-1im .* misc.RTC.k_omegaSH .* z)) .* misc.RTC.domega
  temp23 = -1 ./ cos(misc.RTC.gamma) .* 1im .* misc.RTC.deff .* misc.RTC.omega .^ 2 / misc.NC.c0^2 ./ misc.RTC.k_omega .* temp23[NN:end] .* exp.(1im .* misc.RTC.k_omega .* z)
  temp24 = temp20 + temp23
  temp24[1] = 0
  #  end

  #t3 = @spawn begin
  temp31 = conv(Aop .* exp.(-1im .* misc.RTC.k_omega .* z), Aop .* exp.(-1im .* misc.RTC.k_omega .* z)) * misc.RTC.domega
  temp31 = -1 ./ cos(misc.RTC.gamma) * 1im * misc.RTC.deff .* misc.RTC.omega .^ 2 / 2 / misc.NC.c0^2 ./ misc.RTC.k_omega .* temp31[1:NN] .* exp.(1im .* misc.RTC.k_omegaSH .* z)
  temp31[1] = 0
  #end =#
  #wait.([t1, t2])
  return COdifferentialEqInputs(ATHz=temp11, Aop=temp24, ASH=temp31)
end

#for LN
function diffegy_conv(z, A_kompozit::LNeqInputs, khi, misc::miscInput)::LNeqInputs
  ATHz = A_kompozit.ATHz
  Aop = A_kompozit.Aop
  NN = misc.RTC.NN


  At = ifft(Aop .* 2 * pi * misc.RTC.dnu * NN)

  n2pm = fft(1im * misc.NC.e0 * misc.RTC.omega0 * misc.RTC.pumpRefInd * misc.RTC.n2 / 2 .* abs.(At) .^ 2 .* At) ./ misc.RTC.dnu / 2 / pi / NN

  thzAbsorption = aTHzo(misc.RTC.omega, misc.IN.T, misc.IN.cry)
  thzAbsorption[thzAbsorption.>1e4] .= 1e4
  # thzAbsorption[thzAbsorption.>0] .= 0

  #t1 = begin
  temp11 = conv(reverse(conj(Aop) .* exp.(1im .* misc.RTC.k_omega .* z)), (Aop .* exp.(-1im * misc.RTC.k_omega .* z)))
  temp11 = temp11[NN:end] .* exp.(1im .* misc.RTC.k_OMEGA .* z) .* (-1im .* khi .* misc.RTC.omega .^ 2 / 2 / misc.NC.c0^2 ./ misc.RTC.k_OMEGA) .* misc.RTC.domega .- 1 .* thzAbsorption ./ 2 .* ATHz
  temp11[1] = 0
  #  return temp11
  #end
    # println(sum((-1im .* khi .* misc.RTC.omega .^ 2 / 2 / misc.NC.c0^2 ./ misc.RTC.k_OMEGA) .* misc.RTC.domega))
    # println(sum(( 2 / misc.NC.c0^2 ./ misc.RTC.k_OMEGA)))
    # println(sum((misc.RTC.omega ./ misc.RTC.k_OMEGA)))
    
  #t2 = begin
  temp21 = conv(reverse(conj(ATHz) .* exp.(1im .* misc.RTC.k_OMEGA .* z)), Aop .* exp.(-1im .* misc.RTC.k_omega .* z))
  temp21 = temp21[NN:end] .* exp.(1im .* misc.RTC.k_omega .* z)
  temp22 = conv(Aop .* exp.(-1im .* misc.RTC.k_omega .* z), ATHz .* exp.(-1im .* misc.RTC.k_OMEGA .* z))
  temp22 = temp22[1:NN] .* exp.(1im .* misc.RTC.k_omega .* z)
  temp20 = -n2pm - 1im * khi .* misc.RTC.omega .^ 2 / 2 / misc.NC.c0^2 ./ misc.RTC.k_omega .* (temp21 .+ temp22) .* misc.RTC.domega #=-n2pm -mpaPump=#
  temp20[1] = 0
  return LNeqInputs(ATHz=temp11, Aop=temp20)
end
#=
function RK4_M(f::Function, step::Float64, T::Float64, khi::Float64, Y::differentialEqInputs, misc::miscInput)::Tuple{differentialEqInputs,Float64}
  k1 = f(T, Y, khi, misc)
  k2 = f(T + step / 2, Y + k1 * step / 2, khi, misc)
  k3 = f(T + step / 2, Y + k2 * step / 2, khi, misc)
  k4 = f(T + step, Y + k3 * step, khi, misc)
  Y += 1 / 6 * (k1 + 2 * k2 + 2 * k3 + k4) * step
  return differentialEqInputs(Aop=Y.Aop, ATHz=Y.ATHz, cumulativePhase=Y.cumulativePhase, Nc=0), Y.Nc ./ step
end
=#

function RK4_M(f::Function, step::Float64, T::Float64, khi::Float64, Y::differentialEqInputs, misc::miscInput)::differentialEqInputs
  k1 = f(T, Y, khi, misc)
  k2 = f(T + step / 2, Y + k1 * step / 2, khi, misc)
  k3 = f(T + step / 2, Y + k2 * step / 2, khi, misc)
  k4 = f(T + step, Y + k3 * step, khi, misc)
  Y += 1 / 6 * (k1 + 2 * k2 + 2 * k3 + k4) * step
  return differentialEqInputs(Aop=Y.Aop, ATHz=Y.ATHz, cumulativePhase=Y.cumulativePhase, Nc=0)
end


function RK4_M(f::Function, step::Float64, T::Float64, khi::Float64, Y::COdifferentialEqInputs, misc::miscInput)::COdifferentialEqInputs
  k1 = f(T, Y, khi, misc)
  k2 = f(T + step / 2, Y + k1 * step / 2, khi, misc)
  k3 = f(T + step / 2, Y + k2 * step / 2, khi, misc)
  k4 = f(T + step, Y + k3 * step, khi, misc)
  Y += 1 / 6 * (k1 + 2 * k2 + 2 * k3 + k4) * step
  return COdifferentialEqInputs(Aop=Y.Aop, ATHz=Y.ATHz, ASH=Y.ASH)
end

function RK4_M(f::Function, step::Float64, T::Float64, khi::Float64, Y::LNeqInputs, misc::miscInput)::LNeqInputs
  k1 = f(T, Y, khi, misc)
  k2 = f(T + step / 2, Y + k1 * step / 2, khi, misc)
  k3 = f(T + step / 2, Y + k2 * step / 2, khi, misc)
  k4 = f(T + step, Y + k3 * step, khi, misc)
  Y += 1 / 6 * (k1 + 2 * k2 + 2 * k3 + k4) * step
  return LNeqInputs(Aop=Y.Aop, ATHz=Y.ATHz)
end

function n2value(cry)
  if cry == 4 # GaAs
    n2_ = 5.9e-18 #2023-08-04
  elseif cry == 3
    n2_ = 1.1e-17 # https://www.nature.com/articles/s41566-019-0537-9 
  elseif cry == 0
    n2_ = 1*1e-19
  elseif cry == 2 # ZnTe
    n2_ = 1.2e-17 # A. A. Said et. al "Determination of bound-electronic and free-carrier nonlinearities in ZnSe, GaAs, CdTe, and ZnTe," J. Opt. Soc. Am. B 9, 405-414 (1992)
  end
  return n2_                    # 
end

function deff(cry)
  if cry == 4 #% GaAs
    deff_ = 2 / sqrt(3) * 80e-12 #2023-08-04
  elseif cry == 0
    deff_ = 0
  end
  return deff_
end

function aTHzo(omega, T, cry, NNc = 0)
  if cry == 4
    alpha = 2 .* omega / 3e8 .* imag(sqrt.(er(omega, T, cry)))
  elseif cry == 3
      alpha = 2 .* omega / 3e8 .* imag.(sqrt.(complex.(er(omega, T, cry, NNc))))
  elseif cry == 0
    nu = omega ./ 2 ./ pi
    a0 = 0.69e2 .* 1e12 .^ -2
    b0 = 1.07e-2 .* 1e12 .^ -2
    alpha = (a0 .+ b0 .* T .^ 2) .* nu .^ 2
  elseif cry == 2 # ZnTe
    hbar = 6.582119569e-16 # in eV sec
    alpha = Vector{Float64}(undef, length(omega))
      @inbounds for i in eachindex(omega)
           # Taken from Gallot, Guilhem, et al. "Measurements of the THz absorption..." Applied Physics Letters 74.23 (1999): 3450-3452.
          if (hbar*omega[i]) < 0.019851285
              Ω_TO = 2*pi*5.32e12
              ϵ_el = 7.44
              ϵ_st = 2.58
              γ = 2*pi*0.025e12
              ϵ_ω = ϵ_el + (ϵ_st * Ω_TO^2)/(Ω_TO^2 - omega[i]^2 + 2im * γ * omega[i])
              alpha[i] = 2 * omega[i] / 3e8 * abs(imag( sqrt(complex( ϵ_ω )) )) * 1e2 # last term because alpha is given in cm-1
          elseif (hbar*omega[i]) < 2.3 # I am only extending the above equation to higher frequencies, CHECK when possible
              Ω_TO = 2*pi*5.32e12
              ϵ_el = 7.44
              ϵ_st = 2.58
              γ = 2*pi*0.025e12
              ϵ_ω = ϵ_el + (ϵ_st * Ω_TO^2)/(Ω_TO^2 - (4.81e12)^2 + 2im * γ * 4.81e12) 
              alpha[i] = 2 * 4.81e12 / 3e8 * abs( imag( sqrt(complex.( ϵ_ω )) ) ) * 1e2
          else
              alpha[i] = 2 * omega[i] / 3e8 * abs(imag(sqrt(complex(er(omega[i], T, cry)[i]))))
          end
      end
      
  end

  return alpha
end

function er(omega, T, cry, Nc=0)
  nu = omega / 2 / pi / 3e8 * 0.01
  if cry == 4 #GaAs
    if T == 300 #ord
      e_inf = 11
      nu_L = 292.1
      nu_T = 268.7
      G = 2.4
      nu = omega / 2 / pi / 3e8 * 1e-2

      er_ = e_inf * (1 .+ (nu_L^2 .- nu_T^2) ./ (nu_T^2 .- nu .^ 2 .+ 1im * G * nu))
    end

  elseif cry == 3 # GaP
    tsc = 180e-15
    meff = 0.25 * 9.109e-31
    q = 1.602e-19
    e0 = 8.8541878e-12

    op2 = q^2 * Nc / e0 / meff

    er_ = @. 9.09 + 2.06 * 363.4^2 ./ (363.4^2 - omega .^ 2 * 0.01^2 / (2 * pi * 3e8)^2 - 2 * 1im * 0.55 * omega * 0.01 / (2 * pi * 3e8))
    -op2 ./ (omega .^ 2 + 1im * omega / tsc)

  elseif cry == 2 # ZnTe
      hbar = 6.582119569e-16 # in eV sec
      e0 = 2.28
      e0delta = 3.2
      g0 = 10e-3
      a = 15
      a0x = 0.007
      Gamma = 20e-3
      e1 = 3.78
      e1delta = 4.34
      g1 = 0.19
      g1s = 0.19
      b1 = 2.4
      b2 = 0.75
      b1x = 1.62
      b2x = 0.75
      Gamma2 = 017
      e2 = 5.23
      c = 1.4
      gamma = 0.17
      e1_inf = 0.5

      eps1 = Vector{ComplexF64}(undef, length(omega))
      eps36 = Vector{ComplexF64}(undef, length(omega))
      eps4 = Vector{ComplexF64}(undef, length(omega))
      eps7 = Vector{ComplexF64}(undef, length(omega))
      hw = hbar .* omega
      χ0  = (hw .+ im * Gamma) ./ e0
      χs0 = (hw .+ im * Gamma) ./ e0delta

      fχ0  = @. (2 - sqrt(1 + χ0) - sqrt(1 - χ0)) / χ0^2
      fχs0 = @. (2 - sqrt(1 + χs0) - sqrt(1 - χs0)) / χs0^2

      eps1 = @. a * e0^(-1.5) * (fχ0 + 0.5 * (e0 / e0delta)^(1.5) * fχs0)

      # eps36 in-place
      sum36 = 0.0 + 0.0im
      for n = 1:50
          term1 = @. a0x / n^3 * (
              1 / (e0 - g0 / n^2 - hw - im * Gamma) +
                  0.5 / (e0delta - g0 / n^2 - hw - im * Gamma)
          )
          term2 = @. (1 / (2*n -1)^3) * (
              b1x / (e1 - g1 / (2*n - 1)^2 - hw - im * Gamma2) +
                  b2x / (e1delta - g1s / (2*n - 1)^2 - hw - im * Gamma2)
          )
          sum36 += term1 + term2
      end
      eps36 = sum36
      
      χ1d  = @. (hw + im * Gamma) / e1
      χ1sd = @. (hw + im * Gamma) / e1delta
      eps4 = @. -b1 / χ1d^2 * log(1 - χ1d^2) - b2 / χ1sd^2 * log(1 - χ1sd^2)

      χ2 = hw ./ e2
      eps7 = @. c / (1 - χ2^2 - im * χ2 * gamma)

      # Real part scaled by e1_inf
      # eps_real = e1_inf + real(eps1[i] + eps36[i] + eps4[i] + eps7[i])
      # eps_imag = imag(eps1[i] + eps36[i] + eps4[i] + eps7[i])

      er_ = e1_inf + eps1 + eps36 + eps4 + eps7

      #=
      hbar = 6.582119569e-16 # in eV sec
      er_ = Vector{Float64}(undef, length(omega))
      @inbounds for i in eachindex(omega)
           # Taken from Gallot, Guilhem, et al. "Measurements of the THz absorption..." Applied Physics Letters 74.23 (1999): 3450-3452.
          if (hbar*omega[i]) < 0.019851285
              Ω_TO = 2*pi*5.32e12
              ϵ_el = 7.44
              ϵ_st = 2.58
              γ = 2*pi*0.025e12
              er_[i] = ϵ_el + (ϵ_st * Ω_TO^2)/(Ω_TO^2 - omega[i]^2 + 2im * γ * omega[i])
          elseif (hbar*omega[i]) < 2.3 # I am only extending the above equation to higher frequencies, CHECK when possible
              Ω_TO = 2*pi*5.32e12
              ϵ_el = 7.44
              ϵ_st = 2.58
              γ = 2*pi*0.025e12
              er_[i] = ϵ_el + (ϵ_st * Ω_TO^2)/(Ω_TO^2 - (4.81e12)^2 + 2im * γ * 4.81e12)
          else
    # Constants provided by Sato, Kohzo, and Sadao Adachi. "Optical properties of ZnTe." Journal of applied physics 73.2 (1993): 926-931.
              e0 = 2.28
              e0delta = 3.2
              g0 = 10e-3
              a = 15
              a0x = 0.007
              Gamma = 20e-3
              e1 = 3.78
              e1delta = 4.34
              g1 = 0.19
              g1s = 0.19
              b1 = 2.4
              b2 = 0.75
              b1x = 1.62
              b2x = 0.75
              Gamma2 = 017
              e2 = 5.23
              c = 1.4
              gamma = 0.17
              e1_inf = 0.5

              eps1 = Vector{ComplexF64}(undef, length(omega))
              eps36 = Vector{ComplexF64}(undef, length(omega))
              eps4 = Vector{ComplexF64}(undef, length(omega))
              eps7 = Vector{ComplexF64}(undef, length(omega))
              hw = hbar * omega[i]
              χ0  = (hw + im * Gamma) / e0
              χs0 = (hw + im * Gamma) / e0delta

              fχ0  = (2 - sqrt(1 + χ0) - sqrt(1 - χ0)) / χ0^2
              fχs0 = (2 - sqrt(1 + χs0) - sqrt(1 - χs0)) / χs0^2

              eps1[i] = a * e0^(-1.5) * (fχ0 + 0.5 * (e0 / e0delta)^(1.5) * fχs0)

              # eps36 in-place
              sum36 = 0.0 + 0.0im
              for n = 1:50
                  term1 = a0x / n^3 * (
                      1 / (e0 - g0 / n^2 - hw - im * Gamma) +
                          0.5 / (e0delta - g0 / n^2 - hw - im * Gamma)
                  )
                  term2 = (1 / (2*n -1)^3) * (
                      b1x / (e1 - g1 / (2*n - 1)^2 - hw - im * Gamma2) +
                          b2x / (e1delta - g1s / (2*n - 1)^2 - hw - im * Gamma2)
                  )
                  sum36 += term1 + term2
              end
              eps36[i] = sum36
              
              χ1d  = (hw + im * Gamma) / e1
              χ1sd = (hw + im * Gamma) / e1delta
              eps4[i] = -b1 / χ1d^2 * log(1 - χ1d^2) - b2 / χ1sd^2 * log(1 - χ1sd^2)

              χ2 = hw / e2
              eps7[i] = c / (1 - χ2^2 - im * χ2 * gamma)

              # Real part scaled by e1_inf
              # eps_real = e1_inf + real(eps1[i] + eps36[i] + eps4[i] + eps7[i])
              # eps_imag = imag(eps1[i] + eps36[i] + eps4[i] + eps7[i])

              er_[i] = e1_inf + eps1[i] + eps36[i] + eps4[i] + eps7[i]
          end
      end
      =#
  end
    return er_
end
#end

    

#=
    # The total dielectric constant is given by the addition of five different contribution according to Sato & Sadao, 1993.
    # formula (1)
    
    chi_0 = (hbar .* omega .+ 1im * Gamma) ./ e0
    chi_s0 = (hbar .* omega .+ 1im * Gamma) ./ e0delta

    f_chi0 = (2 .- sqrt.(1 .+ chi_0) .- sqrt.(1 .- chi_0)) ./ (chi_0).^2
    f_chis0  = (2 .- sqrt.(1 .+ chi_s0) .- sqrt.(1 .- chi_s0)) ./ (chi_s0).^2

    eps1 = a*e0^(-1.5) .* (f_chi0 .+ 0.5 * (e0/e0delta)^(1.5) .* f_chis0)

    # formula (3) & (6)
    eps36 = zeros(ComplexF64, length(omega))
    for n = 1:2
        eps36 += ( a0x/n^3 .* ( 1. / (e0 .- (g0/n^2) .- hbar.*omega .- 1im*Gamma ) .+ 0.5*( 1 ./ (e0delta .- (g0/n^2) .- hbar.*omega .- 1im*Gamma) ) )
                  + ( 1/(2*-1)^3 .* ( b1x./ (e1 .- (g1/(2*n-1)^2) .- hbar.*omega .- 1im*Gamma2 )
                                  .+ ( b2x ./ (e1delta .- (g1s/(2*n-1)^2) .- hbar.*omega .- 1im*Gamma) ) ) ) )
    end

    # formula (4)
    chi_1d = (hbar .* omega .+ 1im * Gamma) ./ e1
    chi_1sd = (hbar .* omega .+ 1im * Gamma) ./ e1delta

    eps4 = -b1 .* chi_1d.^(-2) .* log(1 .- chi_1d.^(2)) .- b2 .* chi_1sd.^(-2) .* log(1 .- chi_1sd.^(2) )

    # formula (7)
    chi_2 = hbar .* omega ./ e2

    eps7 = c ./ (1 - chi_2.^2 - 1im .* chi_2 .* gamma)

    # Total Dielectric constant 
    eps_real  = e1_inf .* real.(eps1 .+ eps36 .+ eps4 .+ eps7)
    eps_imag = imag.(eps1 .+ eps36 .+ eps4 .+ eps7)
    
    er_ = eps_real .+ 1im .* eps_imag
    =#

function domainPeriod(nu_THz, lambda, T, cry)
    Λ = 3e8 / (nu_THz .* abs.( nTHzo(2*pi.*nu_THz, T, cry) .- ngp(lambda, T, cry)) )
    return Λ
end

function betaN(cry::Int, order::Int)
  if cry == 3
    if order == 2
      return 4e-11
    elseif order == 3
      return 1.22e-26
    elseif order == 4
      return 3.7e-42
    elseif order == 5
      return 1.14e-57
    elseif order == 6
      return 3.5e-73
    end
  else
    error("BetaN could not return any value")
  end

end

function dfridr(func::Function, x::Float64, h::Float64) # From Numerical Recipes - The art of Scientific Computing, section 5.7 Numerical Derivatives
    ntab::Int64 = 10 # sets maximum size of tableau
    con = 1.4 # stepsize decreased by CON at each iteration
    con2 = con*con 
    big = prevfloat(typemax(Float64))
    safe = 2.0 # return when error is SAFE worse than the best so far
    ans, fac, errt = 0.0, 0.0, 0.0
    a = Array{Float64, 2}(undef, ntab, ntab)
    h == 0 && println("h must be nonzero in dfridr!\n")
    hh = h
    a[1, 1] = (map(func,x+hh) - map(func, x-hh)) / (2.0*hh)
    err = big
    for i in 2:ntab
        hh /= con
        a[1, i] = ( func(x+hh) - func(x-hh) )/ (2.0*hh) # Try new, smaller stepsize
        fac=con2
        for j in 2:i
            a[j, i] = (a[j-1, i]*fac - a[j-1, i-1])/(fac - 1.0) # Compute extrapolations of various orders, requiring no new function evaluations
            fac = con2*fac
            errt = max( (abs(a[j, i] - a[j, i-1])), (a[j, i] - a[j-1, i-1]) )
            if errt < err # If error is decreased, save the improved answer
                err = errt
                ans = a[j, i]
            end
        end
        #
        ( (abs(a[i, i] - a[i-1, i-1]) )  >= safe*err ) && break # If higher order is worse by a significant factor SAFE, then quit early
    end
    return ans
end

function refIndex_ZnTe(ω::Float64)
    e0 = 2.28
    e0delta = 3.2
    a0 = 17.8
    b0 = 1.5
    Γ = 0.18
    hbar = 6.582119569e−16
    hw = hbar * ω
        
    χ0  = (hw .+ 1im * Γ) ./ e0
    χs0 = (hw .+ 1im * Γ) ./ e0delta
    fχ0  = (2 .- sqrt.(1 .+ χ0) .- sqrt.(1 .- χ0)) ./ χ0.^2
    fχs0 = (2 .- sqrt.(1 .+ χs0) .- sqrt.(1 .- χs0)) ./ χs0.^2

    n = real( sqrt( a0 * (fχ0 + 0.5 * (e0 / e0delta)^(1.5) * fχs0) + b0 ))

    return n
end

function DataBaseWriter(FID, saveCounter, Aop, Iop, ATHz, ETHz)
  FID[string(saveCounter)*"/Aop"] = collect(abs.(Aop))
  FID[string(saveCounter)*"/Eop"] = collect(Iop)
  FID[string(saveCounter)*"/ATHz"] = collect(abs.(ATHz))
  FID[string(saveCounter)*"/ETHz"] = collect(ETHz)
end

function DataBaseEnder(FID, z, t, nu, effic, Nc, inp::userInputs, zsave, gamma)
  FID["z"] = collect((z))
  FID["effic"] = collect((effic))
  FID["Nc"] = collect((Nc))
  FID["t"] = collect((t))
  FID["nu"] = collect((nu))
  FID["zsave"] = collect((zsave))
  FID["gamma"] = collect((gamma))

  # Saving user's inputs for extra data

  FID["inp/lambda0"] = collect(inp.lambda0)
  FID["inp/tau"] = collect(inp.tau)
  FID["inp/I0"] = collect(inp.I0)
  FID["inp/dz"] = collect(inp.dz)
  FID["inp/nu0"] = collect(inp.nu0)
  FID["inp/z_end"] = collect(inp.z_end)
  FID["inp/DB_Name"] = (inp.DB_Name)
  FID["inp/DifferentialEquationSum"] = collect(inp.DifferentialEquationSum)
  FID["inp/cry"] = collect(inp.cry)
  FID["inp/T"] = collect(inp.T)
  FID["inp/N"] = collect(inp.N)
  FID["inp/mpa"] = collect(inp.MPAorder)
  FID["inp/multipulse_technique"] = collect(inp.multipulse_technique)
  FID["inp/multipulse_frequence"] = collect(inp.multipulse_frequence)
  FID["inp/chirped"] = collect(inp.chirped)
  FID["inp/periodic_poled"] = collect(inp.periodic_poled)
end

