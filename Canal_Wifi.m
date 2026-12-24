%% Partie 4 : OFDM 802.11a sur canal WiFi multitrajets TGn Model B
% Canal parfaitement connu du recepteur, egalisation ZFE puis MMSE.
clear; close all;
addpath('fonctions');

%% Parametres
p           = parametres_wifi();
snr_vec     = 0:2:30;           % Eb/N0 en dB
nb_paquets  = 8000;             % un tirage du canal par paquet
nb_bits     = p.Nsym * p.Ncbps;

%% Simulation
teb_zfe  = zeros(size(snr_vec));
teb_mmse = zeros(size(snr_vec));
for i = 1:length(snr_vec)
    erreurs_zfe = 0;  erreurs_mmse = 0;
    for paquet = 1:nb_paquets
        % Emission
        bits   = randi([0 1], nb_bits, 1);
        signal = ofdm_modulation(mapping_qpsk(bits), p);

        % Canal multitrajets puis bruit
        h = canal_tgn(p);
        [signal_recu, sigma2] = ajouter_bruit(filter(h, 1, signal), signal, ...
                                              p.Nu, 1, snr_vec(i), p);

        % Reception : grace au prefixe cyclique, Y(k) = H(k)X(k) + B(k)
        Y = ofdm_demodulation(signal_recu, p);
        Y = Y(p.pos_donnees, :);
        H = fft(h(:), p.N);
        H = repmat(H(p.pos_donnees), 1, p.Nsym);

        % Egaliseurs a un coefficient par porteuse
        Z_zfe  = Y ./ H;
        Z_mmse = conj(H) .* Y ./ (abs(H).^2 + sigma2);

        % Decisions
        z = Z_zfe(:).';
        bits_recus  = reshape([real(z) < 0; imag(z) < 0], [], 1);
        erreurs_zfe = erreurs_zfe + sum(bits_recus ~= bits);
        z = Z_mmse(:).';
        bits_recus   = reshape([real(z) < 0; imag(z) < 0], [], 1);
        erreurs_mmse = erreurs_mmse + sum(bits_recus ~= bits);
    end
    teb_zfe(i)  = erreurs_zfe  / (nb_bits * nb_paquets);
    teb_mmse(i) = erreurs_mmse / (nb_bits * nb_paquets);
    fprintf('Eb/N0 = %2d dB : TEB ZFE = %.2e, MMSE = %.2e\n', ...
            snr_vec(i), teb_zfe(i), teb_mmse(i));
end
% ZFE et MMSE donnent le meme TEB : en QPSK, la sortie du MMSE est celle du ZFE
% multipliee par le reel positif |H|^2/(|H|^2+sigma2), qui ne change pas le
% signe des deux voies.

%% Courbes de TEB
g = 10.^(snr_vec/10);
teb_th_awgn     = 0.5 * erfc(sqrt(g));                  % QPSK sur AWGN
teb_th_rayleigh = 0.5 * (1 - sqrt(g ./ (1 + g)));       % QPSK sur Rayleigh

figure;
semilogy(snr_vec, teb_th_awgn, 'k--', snr_vec, teb_th_rayleigh, 'k-', ...
         snr_vec, teb_zfe, 'bs', snr_vec, teb_mmse, 'r+', 'LineWidth', 1.2);
grid on; ylim([1e-5 1]); xlabel('E_b/N_0 (dB)'); ylabel('TEB');
title('OFDM 802.11a, QPSK, canal TGn Model B connu');
legend('QPSK theorique, AWGN', 'QPSK theorique, Rayleigh', ...
       'TGn B + ZFE', 'TGn B + MMSE', 'Location', 'northeast');

%% Reponse en frequence de quelques tirages du canal
figure;
f = -p.N/2:p.N/2-1;
H = zeros(p.N, 4);
for c = 1:4
    H(:, c) = fftshift(fft(canal_tgn(p).', p.N));
end
plot(f, 20*log10(abs(H)), 'LineWidth', 1.2);
grid on; xlabel('Indice de porteuse'); ylabel('|H(k)| (dB)');
title('Quatre tirages du canal TGn Model B');
legend('Tirage 1', 'Tirage 2', 'Tirage 3', 'Tirage 4', 'Location', 'eastoutside');

%% Constellations apres egalisation : un paquet a 10 dB
% Le canal est ramene a un gain de -6 dB pour bien voir l'effet du bruit.
bits   = randi([0 1], nb_bits, 1);
signal = ofdm_modulation(mapping_qpsk(bits), p);
h      = canal_tgn(p);
h      = 0.5 * h / norm(h);
[signal_recu, sigma2] = ajouter_bruit(filter(h, 1, signal), signal, p.Nu, 1, 10, p);
Y = ofdm_demodulation(signal_recu, p);
Y = Y(p.pos_donnees, :);
H = fft(h(:), p.N);
H = repmat(H(p.pos_donnees), 1, p.Nsym);
Z_zfe  = Y ./ H;
Z_mmse = conj(H) .* Y ./ (abs(H).^2 + sigma2);

figure;
subplot(1,2,1); plot(real(Z_zfe(:)), imag(Z_zfe(:)), '.');
grid on; axis equal; axis(2*[-1 1 -1 1]); xlabel('I'); ylabel('Q');
title('ZFE, E_b/N_0 = 10 dB');
subplot(1,2,2); plot(real(Z_mmse(:)), imag(Z_mmse(:)), '.');
grid on; axis equal; axis(2*[-1 1 -1 1]); xlabel('I'); ylabel('Q');
title('MMSE, E_b/N_0 = 10 dB');

teb_vec = teb_zfe;
save('teb_wifi.mat', 'snr_vec', 'teb_vec');
