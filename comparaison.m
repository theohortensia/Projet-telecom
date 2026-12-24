%% Synthese : toutes les chaines sur une meme figure
% Lancer d'abord Canal_AWGN, Canal_Wifi, wifi_code_convolutif et wifi_ldpc, qui
% enregistrent leur TEB dans les fichiers teb_*.mat.
clear; close all;

awgn = load('teb_awgn.mat');
wifi = load('teb_wifi.mat');
conv_ = load('teb_conv.mat');
ldpc = load('teb_ldpc.mat');

snr = 0:0.5:30;
g   = 10.^(snr/10);
teb_th_awgn     = 0.5 * erfc(sqrt(g));
teb_th_rayleigh = 0.5 * (1 - sqrt(g ./ (1 + g)));

figure;
semilogy(snr, teb_th_awgn, 'k--', snr, teb_th_rayleigh, 'k-', ...
         awgn.snr_vec, awgn.teb_vec, 'ko', ...
         wifi.snr_vec, wifi.teb_vec, 'bs', ...
         conv_.snr_vec, conv_.teb_vec, 'r-d', ...
         ldpc.snr_vec, ldpc.teb_vec, 'm-^', 'LineWidth', 1.2);
grid on; ylim([1e-5 1]); xlabel('E_b/N_0 (dB)'); ylabel('TEB');
title('OFDM 802.11a, QPSK : comparaison des chaines simulees');
legend('QPSK theorique, AWGN', 'QPSK theorique, Rayleigh', 'AWGN sans code', ...
       'TGn B sans code', 'TGn B, convolutif (7,1/2) soft', 'TGn B, LDPC 1/2', ...
       'Location', 'southwest');
