function Y = ofdm_demodulation(signal, p)
% Demodulateur OFDM : retrait du prefixe cyclique puis FFT.
% Y : matrice p.N x nombre de symboles OFDM
    y = reshape(signal, p.N + p.Ncp, []);
    Y = fft(y(p.Ncp+1:end, :), p.N, 1);
end
