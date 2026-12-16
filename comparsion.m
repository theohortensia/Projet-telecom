close all
clear all
a = load('teb_awgn.mat');
w = load('teb_wifi.mat');
c = load('teb_conv.mat');
snr = a.snr_vec;
g = 10.^(snr/10);
teb_th_awgn = 0.5*erfc(sqrt(g));
teb_th_rayleigh = 0.5*(1 - sqrt(g./(1+g)));
figure;
semilogy(snr, teb_th_awgn, 'k--', snr, teb_th_rayleigh, 'b--', ...
         a.snr_vec, a.teb_vec, 'k-o', w.snr_vec, w.teb_vec, 'b-s', c.snr_vec, c.teb_vec, 'r-d', 'LineWidth', 1.2);
grid on; xlabel('SNR (dB)'); ylabel('TEB');
title('Comparaison des TEB simules et theoriques');
legend('Theorie BPSK AWGN','Theorie BPSK Rayleigh','Canal AWGN','Canal WiFi (TGn B + ZFE)','WiFi + code convolutif (7,1/2)','Location','southwest');
