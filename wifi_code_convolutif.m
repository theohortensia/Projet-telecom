close all
clear all
% PARAMETRES GENERAUX
    N = 64;                     % Nombre de porteuses
    Nu = 48;                    % Nombre de porteuses utiles
    Np = 16;                    % Nombre de porteuses pour le prefixe cyclique
    n = 4800;                   % Nombre de points    
    
% Implantation de la partie OFDM sur canal AWGN
% Information binaire
    bits = randi([0, 1], n, 1);
    treillis = poly2trellis(7,[133 171]);
    bitscodes = convenc(bits,treillis);
% Mapping BPSK 
    bpsk_symbols = pskmod(bitscodes, 2); 

% Remise en forme du signal pour N porteuses
    symbols_OFDM = reshape(bpsk_symbols, Nu, 2*n/Nu);

% Generation du signal OFDM 
    signal_sous_forme_matricielle = ifft(symbols_OFDM,Nu);
    signal_avec_intervalle = [signal_sous_forme_matricielle(end-Np+1:end,:);signal_sous_forme_matricielle];
    signal = reshape(signal_avec_intervalle, 1, []);

%Canal
  T = 9;
  tau_ns = [0 10 20 30 50 80 110 140 170];
  P_dB = [0 -5.4 -10.8 -16.2 -21.6 -27 -32.4 -37.8 -43.2];
  P = 10.^(P_dB/10);
  h = sqrt(P/2) .* (randn(1,T) + 1j*randn(1,T));
  Fe = 100e6;
  Te = 1/Fe;
  k = round(tau_ns*1e-9/Te);
  hc = zeros(1,max(k)+1);
  hc(k+1) = h;
  signal_recu = filter(hc,1,signal);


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
    symbole_recu = reshape(symbole_egalise, n*2, []);
    bits_recu = pskdemod(symbole_recu, 2);
    bits_decoder = vitdec(bits_recu,treillis,1,'trunc','hard');
%TEB
    nb_erreurs = sum(bits ~= bits_decoder());
    teb = nb_erreurs / n;
    fprintf(' TEB = %d', teb);
