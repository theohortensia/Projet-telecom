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
    n = 4800;                   % Nombre de points    
    M = 2;
    
% Implantation de la partie OFDM sur canal AWGN
% Information binaire
    bits = randi([0, 1], n, 1);
    
% Mapping BPSK 
    bpsk_symbols = pskmod(bits, 2); 

% Remise en forme du signal pour N porteuses
    symbols_OFDM = reshape(bpsk_symbols, Nu, n/Nu);

% Generation du signal OFDM 
    signal_sous_forme_matricielle = ifft(symbols_OFDM,Nu);
    signal_avec_intervalle = [signal_sous_forme_matricielle(end-Np+1:end,:); signal_sous_forme_matricielle];
    signal = reshape(signal_avec_intervalle, 1, []);
    
%Canal
signal_recu = awgn(signal, snr_dB, 'measured'); % Signal en sortie du canal

%Remise en forme du signal pour N porteuses
    signal_recu_matrice = reshape(signal_recu, N, []);
    signal_recu_matrice = signal_recu_matrice(Np+1:end,:);

%FFT
    symbole_recu_matrice = fft(signal_recu_matrice);

%Demodulation
    symbole_recu = reshape(symbole_recu_matrice, n, []);
    bits_recu = pskdemod(symbole_recu, 2);

%TEB
    nb_erreurs = sum(bits ~= bits_recu());
    teb_vec(i) = teb_vec(i) + nb_erreurs / n;
  end
  teb_vec(i) = teb_vec(i)/nIter;
end
figure; semilogy(snr_vec, teb_vec, 'k-o', 'LineWidth', 1.2);
grid on; xlabel('SNR (dB)'); ylabel('TEB');
title('OFDM sur canal AWGN'); legend('Canal AWGN','Location','southwest');
save('teb_awgn.mat','snr_vec','teb_vec');
