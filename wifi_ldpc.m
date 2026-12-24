%% Partie 8 : code LDPC 802.11n, comparaison avec le code convolutif
% Figures 1 et 2 : LDPC (648) et code (7,1/2) soft, rendements 1/2 et 3/4, sur
%                  canal AWGN puis sur canal TGn Model B.
% Figures 3 et 4 : comparaison des quatre algorithmes de decodage LDPC.
% Necessite MATLAB R2021b ou plus recent (ldpcEncode, ldpcDecode).
clear; close all;
addpath('fonctions');

%% Parametres
p            = parametres_wifi();
snr_awgn     = 0:0.5:6;         % Eb/N0 en dB sur canal AWGN
snr_wifi     = 0:3:24;          % Eb/N0 en dB sur canal TGn B
paquets_awgn = 300;
paquets_wifi = 2000;            % un tirage du canal par paquet
nb_codes     = p.Nsym * p.Ncbps;    % bits codes par paquet (2592)
iter_max     = 25;              % iterations du decodeur LDPC
rendements   = [1/2 3/4];

%% Codes convolutifs, codeurs et decodeurs LDPC
codeur = cell(1, 2);  decodeur = cell(1, 2);  code_conv = cell(1, 2);
for r = 1:2
    code_conv{r} = configuration_code('7', rendements(r));
    H = matrice_ldpc(rendements(r));
    codeur{r}   = ldpcEncoderConfig(H);
    decodeur{r} = ldpcDecoderConfig(H, 'bp');
end
longueur = 648;
nb_mots  = nb_codes / longueur;     % 4 mots de code par paquet

%% Comparaison LDPC / convolutif : canal = 1 pour AWGN, 2 pour TGn B
% Lignes 1 et 2 : convolutif 1/2 et 3/4. Lignes 3 et 4 : LDPC 1/2 et 3/4.
teb = cell(1, 2);
for canal = 1:2
    if canal == 1
        snr = snr_awgn;  nb_paquets = paquets_awgn;
    else
        snr = snr_wifi;  nb_paquets = paquets_wifi;
    end
    erreurs = zeros(4, length(snr));
    for i = 1:length(snr)
        for paquet = 1:nb_paquets
            if canal == 1
                h = 1;
            else
                h = canal_tgn(p);
            end
            for r = 1:2
                R = rendements(r);

                % Code convolutif, decodage de Viterbi soft
                code = code_conv{r};
                bits = randi([0 1], nb_codes*R - code.memoire, 1);
                llr  = transmission_ofdm(codage_convolutif(bits, code), h, R, snr(i), p);
                bits_decodes  = decodage_convolutif(llr, code, 'soft');
                erreurs(r, i) = erreurs(r, i) + mean(bits_decodes ~= bits);

                % Code LDPC : une colonne = un mot de code
                bits = randi([0 1], codeur{r}.NumInformationBits, nb_mots);
                mots = double(ldpcEncode(bits, codeur{r}));
                llr  = transmission_ofdm(mots(:), h, R, snr(i), p);
                bits_decodes = double(ldpcDecode(reshape(llr, longueur, nb_mots), ...
                                                 decodeur{r}, iter_max));
                erreurs(r+2, i) = erreurs(r+2, i) + mean(bits_decodes(:) ~= bits(:));
            end
        end
        fprintf('Canal %d, Eb/N0 = %4.1f dB termine\n', canal, snr(i));
    end
    teb{canal} = erreurs / nb_paquets;
end

snrs      = {snr_awgn, snr_wifi};
nom_canal = {'canal AWGN', 'canal TGn Model B'};
for canal = 1:2
    figure;
    semilogy(snrs{canal}, teb{canal}(1,:), 'r-o',  snrs{canal}, teb{canal}(3,:), 'b-s', ...
             snrs{canal}, teb{canal}(2,:), 'r--o', snrs{canal}, teb{canal}(4,:), 'b--s', ...
             'LineWidth', 1.2);
    grid on; ylim([1e-6 1]); xlabel('E_b/N_0 (dB)'); ylabel('TEB');
    title(['LDPC et code convolutif, ' nom_canal{canal}]);
    legend('Convolutif 1/2 soft', 'LDPC 1/2', 'Convolutif 3/4 soft', 'LDPC 3/4', ...
           'Location', 'southwest');
end

% Pour comparaison.m : LDPC 1/2 sur TGn B
snr_vec = snr_wifi;
teb_vec = teb{2}(3,:);
save('teb_ldpc.mat', 'snr_vec', 'teb_vec');

%% Comparaison des algorithmes de decodage (AWGN, rendement 1/2)
algorithmes = {'bp', 'layered-bp', 'norm-min-sum', 'offset-min-sum'};
noms        = {'BP', 'Layered BP', 'Normalized min-sum', 'Offset min-sum'};
snr_algo    = 0:0.25:2.5;
iter_algo   = 10;               % peu d'iterations, pour voir les differences
H           = matrice_ldpc(1/2);
teb_algo    = zeros(4, length(snr_algo));
iter_algo_moy = zeros(4, length(snr_algo));
decodeurs   = cell(1, 4);
for a = 1:4
    decodeurs{a} = ldpcDecoderConfig(H, algorithmes{a});
end
for i = 1:length(snr_algo)
    for paquet = 1:paquets_awgn
        bits = randi([0 1], codeur{1}.NumInformationBits, nb_mots);
        mots = double(ldpcEncode(bits, codeur{1}));
        llr  = transmission_ofdm(mots(:), 1, 1/2, snr_algo(i), p);
        llr  = reshape(llr, longueur, nb_mots);
        for a = 1:4             % memes observations pour les quatre algorithmes
            [bits_decodes, nb_iter] = ldpcDecode(llr, decodeurs{a}, iter_algo);
            teb_algo(a, i)      = teb_algo(a, i) + mean(double(bits_decodes(:)) ~= bits(:));
            iter_algo_moy(a, i) = iter_algo_moy(a, i) + mean(nb_iter);
        end
    end
end
teb_algo      = teb_algo / paquets_awgn;
iter_algo_moy = iter_algo_moy / paquets_awgn;

styles = {'k-o', 'b-s', 'r-^', 'm-d'};
figure;
for a = 1:4
    semilogy(snr_algo, teb_algo(a,:), styles{a}, 'LineWidth', 1.2); hold on;
end
grid on; xlabel('E_b/N_0 (dB)'); ylabel('TEB');
title(sprintf('Algorithmes de decodage LDPC, AWGN, %d iterations au plus', iter_algo));
legend(noms, 'Location', 'southwest');

figure;
for a = 1:4
    plot(snr_algo, iter_algo_moy(a,:), styles{a}, 'LineWidth', 1.2); hold on;
end
grid on; xlabel('E_b/N_0 (dB)'); ylabel('Nombre moyen d''iterations');
title('Vitesse de convergence des decodeurs LDPC, AWGN');
legend(noms, 'Location', 'southwest');
