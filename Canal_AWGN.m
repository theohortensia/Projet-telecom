% Partie 3 : implantation de la partie OFDM IEEE 802.11a sur canal AWGN
% Chaine passe-bas equivalente, mapping QPSK (Gray, puissance 1),
% N = 64 porteuses dont Nu = 48 utiles aux positions de la norme,
% prefixe cyclique de 16 echantillons. Les pilotes sont mises a 0 pour l'instant.
clear all; close all;

%% Parametres generaux
N = 64;                     % Nombre de porteuses
Nu = 48;                    % Nombre de porteuses utiles
Ncp = 16;                   % Longueur du prefixe cyclique (echantillons)
M = 4;                      % Ordre de la modulation (QPSK)
k = log2(M);                % Nombre de bits par symbole
N_symbole = 5000;           % Nombre de symboles OFDM par point de Eb/N0
EbN0_dB = 0:1:8;            % Rapports Eb/N0 testes (dB)

%% Positions des porteuses utiles (norme IEEE 802.11a)
% Indices de porteuses de -26 a 26, sans la porteuse 0 ni les pilotes (+/-7, +/-21)
indices = [-26:-22, -20:-8, -6:-1, 1:6, 8:20, 22:26];
% Passage en indices Matlab de la FFT (1 a N) : k >= 0 -> k+1, k < 0 -> k+N+1
porteuses_utiles = mod(indices, N) + 1;
assert(numel(porteuses_utiles) == Nu);

TEB = zeros(size(EbN0_dB));
for i = 1:length(EbN0_dB)
    %% Emission
    % Information binaire
    nb_bits = Nu * k * N_symbole;
    bits = randi([0, 1], nb_bits, 1);

    % Mapping QPSK (Gray) : 1er bit -> partie reelle, 2e bit -> partie imaginaire
    b = reshape(bits, k, []);
    symboles = ((1 - 2*b(1,:)) + 1j*(1 - 2*b(2,:))) / sqrt(2);

    % Placement des symboles sur les porteuses utiles, les autres a 0
    X = zeros(N, N_symbole);
    X(porteuses_utiles, :) = reshape(symboles, Nu, N_symbole);

    % IFFT puis ajout du prefixe cyclique (copie des Ncp derniers echantillons)
    x = ifft(X, N, 1);
    x_cp = [x(end-Ncp+1:end, :); x];
    signal = reshape(x_cp, 1, []);

    %% Canal AWGN
    P = mean(abs(signal).^2);                       % Puissance du signal emis
    EbN0 = 10^(EbN0_dB(i)/10);                      % Passage en lineaire
    Pne = (N/Nu) * P / (2 * k * EbN0);              % Puissance du bruit (par voie)
    bruit = sqrt(Pne) * (randn(size(signal)) + 1j*randn(size(signal)));
    signal_recu = signal + bruit;

    %% Reception
    % Retrait du prefixe cyclique puis FFT
    y_cp = reshape(signal_recu, N + Ncp, N_symbole);
    y = y_cp(Ncp+1:end, :);
    Y = fft(y, N, 1);

    % Recuperation des porteuses utiles
    symboles_recus = reshape(Y(porteuses_utiles, :), 1, []);

    % Demapping QPSK (decision par signe)
    bits_recus = [real(symboles_recus) < 0; imag(symboles_recus) < 0];
    bits_recus = bits_recus(:);

    %% TEB
    TEB(i) = mean(bits_recus ~= bits);
    fprintf('Eb/N0 = %2d dB : TEB = %.3e\n', EbN0_dB(i), TEB(i));
end

%% Comparaison avec le TEB theorique de la QPSK
TEB_theorique = 0.5 * erfc(sqrt(10.^(EbN0_dB/10)));  % = Q(sqrt(2 Eb/N0))

figure;
semilogy(EbN0_dB, TEB, 'o-'); hold on;
semilogy(EbN0_dB, TEB_theorique, 'r--');
grid on;
xlabel('E_b/N_0 (dB)'); ylabel('TEB');
legend('TEB simule (OFDM QPSK)', 'TEB theorique QPSK');
title('OFDM IEEE 802.11a sur canal AWGN');
% Le TEB simule colle a la courbe theorique de la QPSK : l'OFDM sur canal AWGN
% ne change pas les performances, chaque porteuse voit un canal AWGN independant.
% Le prefixe cyclique n'est pas utile ici (pas de multitrajets) ; avec la formule de Pne
% utilisee, la puissance qu'il consomme n'est pas comptee dans Eb/N0.

%% Constellation recue pour le dernier Eb/N0
figure;
plot(real(symboles_recus(1:2000)), imag(symboles_recus(1:2000)), '.');
grid on; axis equal;
xlabel('Re'); ylabel('Im');
title(sprintf('Constellation recue, E_b/N_0 = %d dB', EbN0_dB(end)));
