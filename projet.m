close all
clear all
% PARAMETRES GENERAUX
    N = 16;                     % Nombre de porteuses
    n = 1600;                   % Nombre de points          

% Information binaire
    bits = randi([0, 1], n, 1);
    
% Mapping BPSK 
    bpsk_symbols = pskmod(bits, 2); 

% Remise en forme du signal pour N porteuses
    symbols_OFDM = reshape(bpsk_symbols, N, n/N);

% Generation du signal OFDM 
    signal_sous_forme_matricielle = ifft(symbols_OFDM,N);
    signal_avec_intervalle = [signal_sous_forme_matricielle(N-1:end,:);signal_sous_forme_matricielle];
    signal = reshape(signal_avec_intervalle, 1, []);
    
%Canal
    hc = (randn(1,3) + 1j*randn(1,3));
    signal_recu = filter(hc, 1, signal);

% Remise en forme du signal pour N porteuses
    signal_recu_matrice = reshape(signal_recu, N+2, []);
    signal_recu_matrice = signal_recu_matrice(3:end,:);

%FFT
    symbole_recu_matrice = fft(signal_recu_matrice);

%Egaliseur ZFE
    H    = fft(hc, N).';
    Heg  = 1 ./ H;
    symbole_egalise = symbole_recu_matrice .* Heg;

%Demodulation
    symbole_recu = reshape(symbole_egalise, n, []);
    bits_recu = pskdemod(symbole_recu, 2);

%TEB
    nb_erreurs = sum(bits ~= bits_recu());
    teb = nb_erreurs / n;
    fprintf(' TEB = %d', teb);
