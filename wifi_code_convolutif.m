%% Partie 5 : ajout du code convolutif
% Figures 1 et 2 : codes (3,1/2) et (7,1/2), decodages hard et soft.
% Figures 3 et 4 : code (7,1/2) poinconne aux rendements 2/3 et 3/4.
% Chaque comparaison est faite sur canal AWGN puis sur canal TGn Model B.
clear; close all;
addpath('fonctions');

%% Parametres
p          = parametres_wifi();
snr_awgn   = 0:0.5:8;           % Eb/N0 en dB sur canal AWGN
snr_wifi   = 0:3:24;            % Eb/N0 en dB sur canal TGn B
paquets_awgn = 300;
paquets_wifi = 4000;            % un tirage du canal par paquet
nb_codes   = p.Nsym * p.Ncbps;  % bits codes par paquet (2592)

% Configurations comparees : code, type de decodage
codes  = {configuration_code('3', 1/2), configuration_code('3', 1/2), ...
          configuration_code('7', 1/2), configuration_code('7', 1/2), ...
          configuration_code('7', 2/3), configuration_code('7', 3/4)};
types  = {'hard', 'soft', 'hard', 'soft', 'soft', 'soft'};
noms   = {'(3,1/2) hard', '(3,1/2) soft', '(7,1/2) hard', '(7,1/2) soft', ...
          '(7,1/2) poinconne 2/3, soft', '(7,1/2) poinconne 3/4, soft'};
styles = {'b--s', 'b-s', 'r--o', 'r-o', 'm-^', 'g-d'};

%% Simulation : canal = 1 pour AWGN, canal = 2 pour TGn B
teb = cell(1, 2);
for canal = 1:2
    if canal == 1
        snr = snr_awgn;  nb_paquets = paquets_awgn;
    else
        snr = snr_wifi;  nb_paquets = paquets_wifi;
    end
    erreurs = zeros(length(codes), length(snr));
    for i = 1:length(snr)
        for paquet = 1:nb_paquets
            if canal == 1
                h = 1;
            else
                h = canal_tgn(p);       % meme canal pour toutes les configurations
            end
            for c = 1:length(codes)
                nb_bits = round(nb_codes * codes{c}.R) - codes{c}.memoire;
                bits = randi([0 1], nb_bits, 1);
                bits_codes = codage_convolutif(bits, codes{c});
                llr = transmission_ofdm(bits_codes, h, codes{c}.R, snr(i), p);
                bits_decodes = decodage_convolutif(llr, codes{c}, types{c});
                erreurs(c, i) = erreurs(c, i) + sum(bits_decodes ~= bits) / nb_bits;
            end
        end
        fprintf('Canal %d, Eb/N0 = %4.1f dB termine\n', canal, snr(i));
    end
    teb{canal} = erreurs / nb_paquets;
end

%% Courbes
g_awgn = 10.^(snr_awgn/10);
g_wifi = 10.^(snr_wifi/10);
teb_sans_code = {0.5*erfc(sqrt(g_awgn)), 0.5*(1 - sqrt(g_wifi./(1 + g_wifi)))};
snrs       = {snr_awgn, snr_wifi};
nom_canal  = {'canal AWGN', 'canal TGn Model B'};
position_legende = {'northeast', 'southwest'};
groupes    = {1:4, 4:6};
titres     = {'Codes convolutifs', 'Poinconnage du code (7,1/2)'};

for groupe = 1:2
    for canal = 1:2
        figure;
        semilogy(snrs{canal}, teb_sans_code{canal}, 'k-', 'LineWidth', 1.2);
        hold on;
        for c = groupes{groupe}
            semilogy(snrs{canal}, teb{canal}(c,:), styles{c}, 'LineWidth', 1.2);
        end
        grid on; ylim([1e-5 1]); xlabel('E_b/N_0 (dB)'); ylabel('TEB');
        title([titres{groupe} ', ' nom_canal{canal}]);
        legend([{'Sans code (theorie)'}, noms(groupes{groupe})], ...
               'Location', position_legende{canal});
    end
end

% Pour comparaison.m : code (7,1/2) soft sur TGn B
snr_vec = snr_wifi;
teb_vec = teb{2}(4,:);
save('teb_conv.mat', 'snr_vec', 'teb_vec');
