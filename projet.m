close all
clear all
% PARAMETRES GENERAUX
    N = 64;                     % Nombre de porteuses
    Nu = 48;                    % Nombre de porteuses utiles
    Np = 16;                    % Nombre de porteuses pour le prefixe cyclique
    n = 1600;                   % Nombre de points    
    
% Implantation de la partie OFDM sur canal AWGN
% Information binaire
    bits = randi([0, 1], n, 1);
    
% Mapping BPSK 
    bpsk_symbols = pskmod(bits, 2); 

% Remise en forme du signal pour N porteuses
    symbols_OFDM = reshape(bpsk_symbols, Nu, n/Nu);

% Generation du signal OFDM 
    signal_sous_forme_matricielle = ifft(symbols_OFDM,Nu);
    signal_avec_intervalle = [zeros(Np,n/Nu);signal_sous_forme_matricielle];
    signal = reshape(signal_avec_intervalle, 1, []);
    
%Canal
%    hc = (randn(1,3) + 1j*randn(1,3));
%    signal_recu = filter(hc, 1, signal);
snr_dB = 10;                  % Rapport signal/bruit en dB
P = 1;
Pne = (N/Nu) × (P/(2*log2(M)*snr_dB))
signal_recu = awgn(signal, P/Pne, 'measured'); % Signal en sortie du canal

%Remise en forme du signal pour N porteuses
    signal_recu_matrice = reshape(signal_recu, N, []);
    signal_recu_matrice = signal_recu_matrice(Np+1:end,:);

%FFT
    symbole_recu_matrice = fft(signal_recu_matrice);

%Egaliseur ZFE
%    H    = fft(hc, N).';
%    Heg  = 1 ./ H;
%    symbole_egalise = symbole_recu_matrice .* Heg;

%Demodulation
    symbole_recu = reshape(symbole_egalise, n, []);
    bits_recu = pskdemod(symbole_recu, 2);

%TEB
    nb_erreurs = sum(bits ~= bits_recu());
    teb = nb_erreurs / n;
    fprintf(' TEB = %d', teb);
