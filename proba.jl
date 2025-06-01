
lambda0 = 1030e-9
I0 = 100e13
T = 300
e0 = 8.8541878128e-12
c = 3e8
nu0 = 1e12
omega0 = 2 * pi * c / lambda0
tau = 500e-15
chtau = 5000e-15
N = 4e4
cry = 0

omegaMAX = 1.2 * omega0

dt = 2 * pi / omegaMAX
t = (0:N-1) * dt
t = t .- t[end] / 2

domega = omegaMAX / N
dnu = domega / 2 / pi

omega = (0:N-1) * domega
nu = omega / 2 / pi

GDD = tau^2/(4*log(2))*sqrt(chtau^2/tau^2-1)

I0 = I0*sqrt(tau^4+(4*log(2)*GDD)^2)/tau^2

np0 =  neo(lambda0, T, cry)
A0t = sqrt(2 * I0 / neo(lambda0, T, cry) / e0 / c)
    alpha = 1/(2*GDD+tau^4/(8*log(2)^2*GDD))
    GD = 1*2*pi*nu0/2/alpha
    Aot = A0t * exp.(-2 * log(2) * t .^ 2 / tau^2) .* exp.(1im * omega0 * t)/2
    Aop1 = fft(Aot) .* exp.(1im * (k_omega - k_omega0) * elochirp) * dt / 2 / pi
    Aop2 = fft(Aot) .* exp.(1im*GD/2 .* (omega .- omega0) + 1im*GDD/2 .* (omega .- omega0).^2) .* dt/2/pi .+
      fft(Aot) .* exp.(-1im*GD/2 .* (omega .- omega0) + 1im*GDD/2 .* (omega .- omega0).^2) .* dt/2/pi

      Iop = real.(np0 * e0 * c / 2 .* abs.((ifft(Aop)) * omegaMAX) .^ 2)