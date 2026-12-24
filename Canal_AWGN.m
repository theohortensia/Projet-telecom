%% Partie 3 : OFDM 802.11a sur canal AWGN, mapping QPSK
% Verifie que le TEB simule suit le TEB theorique de la QPSK.
clear; close all;
addpath('fonctions');

%% Parametres
p           = parametres_wifi();
snr_vec     = 0:1:9;            % Eb/N0 en dB
nb_paquets  = 1000;             % paquets de 27 symboles OFDM par point
nb_bits     = p.Nsym * p.Ncbps; % bits par paquet

%% Simulation
teb_vec = zeros(size(snr_vec));
for i = 1:length(snr_vec)
    nb_erreurs = 0;
    for paquet = 1:nb_paquets
        % Emission
        bits   = randi([0 1], nb_bits, 1);
        signal = ofdm_modulation(mapping_qpsk(bits), p);

        % Canal : bruit seul, sans codage (rendement 1)
        signal_recu = ajouter_bruit(signal, signal, p.Nu, 1, snr_vec(i), p);

        % Reception : FFT puis decision sur le signe de chaque voie
        Y = ofdm_demodulation(signal_recu, p);
        Z = Y(p.pos_donnees, :);
        Z = Z(:).';
        bits_recus = reshape([real(Z) < 0; imag(Z) < 0], [], 1);
        nb_erreurs = nb_erreurs + sum(bits_recus ~= bits);
    end
    teb_vec(i) = nb_erreurs / (nb_bits * nb_paquets);
    fprintf('Eb/N0 = %2d dB : TEB = %.2e\n', snr_vec(i), teb_vec(i));
end

%% Courbes
teb_theorique = 0.5 * erfc(sqrt(10.^(snr_vec/10)));     % QPSK sur AWGN

figure;
semilogy(snr_vec, teb_theorique, 'k-', snr_vec, teb_vec, 'ro', 'LineWidth', 1.2);
grid on; xlabel('E_b/N_0 (dB)'); ylabel('TEB');
title('OFDM 802.11a, QPSK, canal AWGN');
legend('QPSK theorique', 'OFDM simule', 'Location', 'southwest');

save('teb_awgn.mat', 'snr_vec', 'teb_vec');
