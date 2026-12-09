% Mini projet OFDM 
clear all; close all;

%% Parametres generaux
N = 16;                     % Nombre de porteuses
N_symbole = 16000;          % nombre de symboles OFDM
Ts = 1;                     % periode d'echantillonnage
Tsporteuse = N * Ts;        % Duree symbole OFDM
Fe = 1 / Ts;                % Frequence d'echantillonnage

% Information binaire et mapping 
bits = randi([0, 1], N, N_symbole);
symbole = 2 * bits - 1;

%% emission
X1 = zeros(N, N_symbole);
X1(5, :) = symbole(5, :);               % 1 porteuse
signal1 = reshape(ifft(X1, N, 1), 1, []);
[dsp1, f1] = pwelch(signal1, [], [], 1024, Fe);

X2 = zeros(N, N_symbole);
X2([5, 11], :) = symbole([5, 11], :);   % 2 porteuses
signal2 = reshape(ifft(X2, N, 1), 1, []);
[dsp2, f2] = pwelch(signal2, [], [], 1024, Fe);

X3 = zeros(N, N_symbole);
X3(5:12, :) = symbole(5:12, :);         % 8 porteuses centrales
signal3 = reshape(ifft(X3, N, 1), 1, []);
[dsp3, f3] = pwelch(signal3, [], [], 1024, Fe);

figure;
subplot(3,1,1);
plot(f1 * N, 10*log10(dsp1)); 
grid on;
xlabel('Indice de porteuse'); 
ylabel('DSP (dB)'); % axe en indice de porteuse pour ne voir que des valeurs positives.
title('1 porteuse active ( 4)');

subplot(3,1,2);
plot(f2 * N, 10*log10(dsp2));
grid on;
xlabel('Indice de porteuse');
ylabel('DSP (dB)');
title('2 porteuses actives ( 4 et 10)');

subplot(3,1,3);
plot(f3 * N, 10*log10(dsp3)); 
grid on;
xlabel('Indice de porteuse'); 
ylabel('DSP (dB)');
title('8 porteuses centrales ( 4 a 11)');
% Lorsqu'une seule porteuse est active on peut distinguer un seul pic de forme sinc**2, centré sur l'indice numéro 4 
% LOrsque 2 porteuses sont acives , on peut voir 2 sinc**2 centrés sur les indices 4 et 10. On remarque que les porteuses sont orthogonales.
% Lorsqu'on a 8 porteuses la DSP est plate pour les indices centraux car les sinc**2 se combinent.

%% 2.2 Reception sans canal
signal = reshape(ifft(symbole, N, 1), 1, []);
Y = reshape(signal, N, N_symbole);
Z = fft(Y, N, 1);
bits_recus = real(Z) > 0;
TEB_sans_canal = mean(bits_recus(:) ~= bits(:));
fprintf('TEB sans canal : %g\n', TEB_sans_canal);
% Puisque la FFT est l'inverse de l'IFFT et qu'on a ni bruit ni canal la TEB vaut 0.

%% 3.1 Canal multitrajets sans interval de garde
rng(1); % même canal à chaque exécution pour que les commentaires soient cohérents
K = 5; % nombre de trajets
P = exp(-(0:K-1)/2); % puissances décroissantes avec le retard
P = P / sum(P);
h = sqrt(P/2) .* (randn(1, K) + 1j*randn(1, K)); % Rayleigh

[Hf, fH] = freqz(h, 1, 1024, 'whole', Fe);
H = fft(h, N); % H(k) sur chaque porteuse

figure;
subplot(2,1,1);
plot(fH * N, 20*log10(abs(Hf)));
grid on;
xlabel('Indice de porteuse'); ylabel('|H(f)| (dB)');
title('module de la reponse en frequence');

subplot(2,1,2);
plot(fH * N, rad2deg(angle(Hf)));
grid on;
xlabel('Indice de porteuse'); ylabel('Phase (degres)');
title('Phase de la reponse en frequence');

% le canal est sur 4 échantillons, on cherche N tq 4/(N+4)= 0,2  donc N=16
L_cp = K - 1;
N_necessaire = 4 * L_cp;
fprintf('Nombre de porteuses necessaire (20%% perte) : %d\n', N_necessaire);

signal_canal = filter(h, 1, signal);

[dsp_av, f_av] = pwelch(signal,       [], [], 1024, Fe);
[dsp_ap, f_ap] = pwelch(signal_canal, [], [], 1024, Fe);

figure;
plot(f_av * N, 10*log10(dsp_av)); hold on;
plot(f_ap * N, 10*log10(dsp_ap));
grid on;
xlabel('Indice de porteuse'); ylabel('DSP (dB)');
title('DSP avant et apres passage dans le canal');
legend('Avant canal', 'Apres canal');
% Puisque l'entrée est plate, le DSP en sortie est du type de /H(f)/**2; canal selectif en frequence 

p1 = 3; p2 = 11; % indices 2 et 10
Z_canal = fft(reshape(signal_canal, N, N_symbole), N, 1);

figure;
subplot(1,2,1);
plot(real(Z_canal(p1,:)), imag(Z_canal(p1,:)), '.'); grid on; axis equal;
xlabel('Re'); ylabel('Im');
title(sprintf('Porteuse %d - Sans IG', p1-1));

subplot(1,2,2);
plot(real(Z_canal(p2,:)), imag(Z_canal(p2,:)), '.'); grid on; axis equal;
xlabel('Re'); ylabel('Im');
title(sprintf('Porteuse %d - Sans IG', p2-1));
% Les +/- 1 sont atténues par H(k). Les nuages quand à eux provienent de IES et IEP

TEB_canal_sans_IG = mean((real(Z_canal(:)) > 0) ~= bits(:));
fprintf('TEB sans intervalle de garde : %g\n', TEB_canal_sans_IG);
% le TEB n'est pas nul à caude de l'ies

%% 3.2 Intervalle de garde compose de zeros
X_emis = ifft(symbole, N, 1);
signal_IG = reshape([zeros(L_cp, N_symbole); X_emis], 1, []);
signal_IG_canal = filter(h, 1, signal_IG);
Y_IG = reshape(signal_IG_canal, N + L_cp, N_symbole);
Z_IG = fft(Y_IG(L_cp+1:end, :), N, 1);

figure;
subplot(1,2,1);
plot(real(Z_IG(p1,:)), imag(Z_IG(p1,:)), '.'); grid on; axis equal;
xlabel('Re'); ylabel('Im');
title(sprintf('Porteuse %d - IG zeros', p1-1));

subplot(1,2,2);
plot(real(Z_IG(p2,:)), imag(Z_IG(p2,:)), '.'); grid on; axis equal;
xlabel('Re'); ylabel('Im');
title(sprintf('Porteuse %d - IG zeros', p2-1));
% Ici les nuages sont plus resserrés : il n'y a plus d'IES, mais la convolution est encore linéaire  donc il va rester de l'IEP.

TEB_IG = mean((real(Z_IG(:)) > 0) ~= bits(:));
fprintf('TEB avec IG de zeros : %g\n', TEB_IG);
% Le TEB est ici non nul à cause de l'IEP restante ainsi que la rotation de phase due à H(k).
% ajouter un IG d'au moins L_cp échantillons supprime l'IES mais réduit le débit utile de 20 %.

%% 3.3 Prefixe cyclique
signal_CP = reshape([X_emis(end-L_cp+1:end, :); X_emis], 1, []); % ±H(k)
signal_CP_canal = filter(h, 1, signal_CP);
Y_CP = reshape(signal_CP_canal, N + L_cp, N_symbole);
Z_CP = fft(Y_CP(L_cp+1:end, :), N, 1);

figure;
subplot(1,2,1);
plot(real(Z_CP(p1,:)), imag(Z_CP(p1,:)), 'o'); hold on;
plot(real([H(p1) -H(p1)]), imag([H(p1) -H(p1)]), 'r+', 'MarkerSize', 12); 
grid on; axis equal; axis(1.5*abs(H(p1))*[-1 1 -1 1]);
xlabel('Re'); ylabel('Im');
title(sprintf('Porteuse %d - CP', p1-1));

subplot(1,2,2);
plot(real(Z_CP(p2,:)), imag(Z_CP(p2,:)), 'o'); hold on;
plot(real([H(p2) -H(p2)]), imag([H(p2) -H(p2)]), 'r+', 'MarkerSize', 12); % ±H(k)
grid on; axis equal; axis(1.5*abs(H(p2))*[-1 1 -1 1]);
xlabel('Re'); ylabel('Im');
title(sprintf('Porteuse %d - CP', p2-1));
% On n'a plus que 2 points en +/-H(k) : ici on voit bien que   Z(k) = H(k)*X(k) sans IES ni IEP.

TEB_CP = mean((real(Z_CP(:)) > 0) ~= bits(:));
fprintf('TEB avec prefixe cyclique : %g\n', TEB_CP);
% Le TEB n'est pas nul car sur les porteuses où Re(H(k)) < 0, le signe de la partie réelle est inversée.
% Le préfixe cyclique supprime IES et IEP.

%% 3.4 Prefixe cyclique + egalisation ZFE
Heg = 1 ./ H(:); % Heg(k) = 1/H(k)
Z_eg = Z_CP .* Heg;

figure;
subplot(1,2,1);
plot(real(Z_eg(p1,:)), imag(Z_eg(p1,:)), 'o'); grid on; axis equal; axis([-1.5 1.5 -1.5 1.5]);
xlabel('Re'); ylabel('Im');
title(sprintf('Porteuse %d - CP + ZFE', p1-1));

subplot(1,2,2);
plot(real(Z_eg(p2,:)), imag(Z_eg(p2,:)), 'o'); grid on; axis equal; axis([-1.5 1.5 -1.5 1.5]);
xlabel('Re'); ylabel('Im');
title(sprintf('Porteuse %d - CP + ZFE', p2-1));

TEB_eg = mean((real(Z_eg(:)) > 0) ~= bits(:));
fprintf('TEB avec CP + ZFE : %g\n', TEB_eg);
% Après égalisation par 1/H(k), on retrouve bien -1 et +1 et le TEB est nul