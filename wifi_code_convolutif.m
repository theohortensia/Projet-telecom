close all
clear all
snr_vec = 1:2:15;  nIter = 50;
teb_vec = zeros(size(snr_vec));
for i = 1:length(snr_vec)
  snr_dB = snr_vec(i);
  for it = 1:nIter
% PARAMETRES GENERAUX
    N = 64;                     % Nombre de porteuses
    Nu = 48;                    % Nombre de porteuses utiles
    Np = 16;                    % Nombre de porteuses pour le prefixe cyclique
    n = 4794;                   % Nombre de points    
    
% Implantation de la partie OFDM sur canal AWGN
% Information binaire
    bits = randi([0, 1], n, 1);
    treillis = poly2trellis(7,[133 171]);
    bitscodes = convenc([bits; zeros(6,1)], treillis);
% Mapping BPSK 
    bpsk_symbols = pskmod(bitscodes, 2); 

% Remise en forme du signal pour N porteuses
    symbols_OFDM = reshape(bpsk_symbols, Nu, 2*(n+6)/Nu);

% Generation du signal OFDM 
    signal_sous_forme_matricielle = ifft(symbols_OFDM,Nu);
    signal_avec_intervalle = [signal_sous_forme_matricielle(end-Np+1:end,:); signal_sous_forme_matricielle];
    signal = reshape(signal_avec_intervalle, 1, []);

%Canal
  T = 9;
  tau_ns = [0 10 20 30 50 80 110 140 170];
  P_dB = [0 -5.4 -10.8 -16.2 -21.6 -27 -32.4 -37.8 -43.2];
  P = 10.^(P_dB/10);
  P = P/sum(P);
  h = sqrt(P/2) .* (randn(1,T) + 1j*randn(1,T));
  Fe = 20e6;
  Te = 1/Fe;
  k = round(tau_ns*1e-9/Te);
  hc = zeros(1,max(k)+1);
  for m = 1:T, hc(k(m)+1) = hc(k(m)+1) + h(m); end
  signal_recu = filter(hc,1,signal);
  signal_recu = awgn(signal_recu, snr_dB, 'measured');


%Remise en forme du signal pour N porteuses
    signal_recu_matrice = reshape(signal_recu, N, []);
    signal_recu_matrice = signal_recu_matrice(Np+1:end,:);

%FFT
    symbole_recu_matrice = fft(signal_recu_matrice);
    
%Egaliseur ZFE
    H    = fft(hc, Nu).';
    Heg  = 1 ./ H;
    symbole_egalise = symbole_recu_matrice .* Heg;
    
%Demodulation
    symbole_recu = reshape(symbole_egalise, 2*(n+6), []);
    bits_recu = pskdemod(symbole_recu, 2);
    bits_decoder = vitdec(bits_recu,treillis,35,'term','hard');
%TEB
    nb_erreurs = sum(bits ~= bits_decoder(1:n));
    teb_vec(i) = teb_vec(i) + nb_erreurs / n;
  end
  teb_vec(i) = teb_vec(i)/nIter;
end
figure; semilogy(snr_vec, teb_vec, 'b-s', 'LineWidth', 1.2);
grid on; xlabel('SNR (dB)'); ylabel('TEB');
title('OFDM + code convolutif (7,1/2) sur canal TGn B avec ZFE'); legend('WiFi + code convolutif (7,1/2)','Location','southwest');
save('teb_conv.mat','snr_vec','teb_vec');
