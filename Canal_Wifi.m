% Partie 4 : implantation de la partie OFDM IEEE 802.11a sur canal WiFi
% Canal multitrajets TGn Model B (bureau), echantillonne a Ts = 1/Fe,
% egalisation ZFE ou MMSE avec un canal suppose parfaitement connu.
% Meme chaine que Canal_AWGN.m : QPSK, 64 porteuses dont 48 utiles, CP de 16.
clear all; close all;

%% Parametres generaux
N = 64;                     % Nombre de porteuses
Nu = 48;                    % Nombre de porteuses utiles
Ncp = 16;                   % Longueur du prefixe cyclique (echantillons)
M = 4;                      % Ordre de la modulation (QPSK)
k = log2(M);                % Nombre de bits par symbole
Fe = 20e6;                  % Frequence d'echantillonnage (20 MHz)
Ts = 1 / Fe;                % Periode d'echantillonnage (50 ns)
N_symbole = 10;             % Symboles OFDM par realisation du canal
N_realisations = 2000;      % Realisations du canal par point de Eb/N0
EbN0_dB = 0:2:24;           % Rapports Eb/N0 testes (dB)

% Positions des porteuses utiles (norme IEEE 802.11a), sans 0 ni pilotes (+/-7, +/-21)
indices = [-26:-22, -20:-8, -6:-1, 1:6, 8:20, 22:26];
porteuses_utiles = mod(indices, N) + 1;

%% Canal TGn Model B
tau = [0 10 20 30 50 80 110 140 170] * 1e-9;                % Retards (s)
P_dB = [0 -5.4 -10.8 -16.2 -21.6 -27 -32.4 -37.8 -43.2];     % Puissances relatives (dB)
P_trajets = 10.^(P_dB/10);
P_trajets = P_trajets / sum(P_trajets);   % Puissance totale du canal normalisee a 1

% Echantillonnage de la reponse impulsionnelle a Ts : chaque trajet est
% rattache a l'echantillon le plus proche (retards de 0 a 170 ns -> 4 coefficients)
indices_retard = round(tau / Ts) + 1;
L = max(indices_retard);                  % Longueur du canal echantillonne
fprintf('Longueur du canal echantillonne : %d echantillons (CP = %d)\n', L, Ncp);

% Une realisation du canal : chaque beta_k gaussien complexe centre (Rayleigh)
tirer_canal = @() accumarray(indices_retard(:), ...
    sqrt(P_trajets(:)/2) .* (randn(9,1) + 1j*randn(9,1)), [L 1]).';

%% Exemple de reponse en frequence
h_exemple = tirer_canal();
Nf = 1024;
Hf = fftshift(fft(h_exemple, Nf));
f = (-Nf/2:Nf/2-1) * Fe / Nf;
figure;
plot(f / 1e6, 20*log10(abs(Hf)));
grid on;
xlabel('Frequence (MHz)'); ylabel('|H(f)| (dB)');
title('Exemple de reponse en frequence du canal TGn Model B');
% Le canal est selectif en frequence : certaines porteuses sont fortement attenuees.

%% Simulation du TEB
TEB_ZFE = zeros(size(EbN0_dB));
TEB_MMSE = zeros(size(EbN0_dB));
for i = 1:length(EbN0_dB)
    EbN0 = 10^(EbN0_dB(i)/10);
    nb_erreurs_ZFE = 0; nb_erreurs_MMSE = 0; nb_bits_total = 0;
    for r = 1:N_realisations
        %% Emission (identique a Canal_AWGN.m)
        nb_bits = Nu * k * N_symbole;
        bits = randi([0, 1], nb_bits, 1);
        b = reshape(bits, k, []);
        symboles = ((1 - 2*b(1,:)) + 1j*(1 - 2*b(2,:))) / sqrt(2);
        X = zeros(N, N_symbole);
        X(porteuses_utiles, :) = reshape(symboles, Nu, N_symbole);
        x = ifft(X, N, 1);
        x_cp = [x(end-Ncp+1:end, :); x];
        signal = reshape(x_cp, 1, []);

        %% Canal multitrajets (stationnaire sur la realisation) + bruit
        h = tirer_canal();
        signal_canal = filter(h, 1, signal);
        P = mean(abs(signal).^2);                    % Puissance du signal emis
        Pne = (N/Nu) * P / (2 * k * EbN0);           % Puissance du bruit (par voie)
        bruit = sqrt(Pne) * (randn(size(signal)) + 1j*randn(size(signal)));
        signal_recu = signal_canal + bruit;

        %% Reception : retrait du CP puis FFT
        y_cp = reshape(signal_recu, N + Ncp, N_symbole);
        Y = fft(y_cp(Ncp+1:end, :), N, 1);

        %% Egalisation (canal parfaitement connu)
        H = fft(h, N).';                             % H(k) sur chaque porteuse
        sigma2 = N * 2 * Pne;                        % Variance du bruit par porteuse apres FFT
        W_ZFE = 1 ./ H;
        W_MMSE = conj(H) ./ (abs(H).^2 + sigma2);    % Puissance des symboles = 1
        Z_ZFE = Y .* W_ZFE;
        Z_MMSE = Y .* W_MMSE;

        %% Demapping QPSK et comptage des erreurs
        s_ZFE = reshape(Z_ZFE(porteuses_utiles, :), 1, []);
        s_MMSE = reshape(Z_MMSE(porteuses_utiles, :), 1, []);
        bits_ZFE = [real(s_ZFE) < 0; imag(s_ZFE) < 0];
        bits_MMSE = [real(s_MMSE) < 0; imag(s_MMSE) < 0];
        nb_erreurs_ZFE = nb_erreurs_ZFE + sum(bits_ZFE(:) ~= bits);
        nb_erreurs_MMSE = nb_erreurs_MMSE + sum(bits_MMSE(:) ~= bits);
        nb_bits_total = nb_bits_total + nb_bits;
    end
    TEB_ZFE(i) = nb_erreurs_ZFE / nb_bits_total;
    TEB_MMSE(i) = nb_erreurs_MMSE / nb_bits_total;
    fprintf('Eb/N0 = %2d dB : TEB ZFE = %.3e, TEB MMSE = %.3e\n', ...
        EbN0_dB(i), TEB_ZFE(i), TEB_MMSE(i));
end

%% Comparaison avec les TEB theoriques
g = 10.^(EbN0_dB/10);
TEB_AWGN = 0.5 * erfc(sqrt(g));                  % QPSK sur canal AWGN
TEB_Rayleigh = 0.5 * (1 - sqrt(g ./ (1 + g)));   % QPSK sur canal de Rayleigh non selectif

figure;
semilogy(EbN0_dB, TEB_ZFE, 'o-'); hold on;
semilogy(EbN0_dB, TEB_MMSE, 'x-');
semilogy(EbN0_dB, TEB_Rayleigh, 'k--');
semilogy(EbN0_dB, TEB_AWGN, 'r--');
grid on; ylim([1e-5 1]);
xlabel('E_b/N_0 (dB)'); ylabel('TEB');
legend('Simule, ZFE', 'Simule, MMSE', 'Theorique QPSK Rayleigh', 'Theorique QPSK AWGN');
title('OFDM IEEE 802.11a sur canal TGn Model B');
% Grace au prefixe cyclique (16 echantillons > 4 echantillons de canal), chaque
% porteuse voit un canal plat Z(k) = H(k)X(k) + bruit : il n'y a ni IES ni IEP.
% Chaque H(k) suit une loi de Rayleigh, donc le TEB suit la courbe theorique de la
% QPSK sur canal de Rayleigh : il ne decroit qu'en 1/(Eb/N0), bien plus lentement
% que sur canal AWGN, a cause des porteuses tombees dans un evanouissement.
% En QPSK, ZFE et MMSE donnent les memes decisions : l'egaliseur MMSE vaut celui
% du ZFE multiplie par un reel positif |H|^2/(|H|^2+sigma2), ce qui ne change pas
% le signe des parties reelle et imaginaire. La difference n'apparaitrait qu'avec
% une modulation a plusieurs niveaux d'amplitude (16-QAM, 64-QAM) ou avec un
% decodage soft (partie 5).
