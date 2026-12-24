%% Partie 6 : ajout des entrelaceurs 802.11a
% Code (7,1/2), decodage soft, avec et sans entrelacement, sur deux canaux :
%  - TGn Model B, dont |H(k)| ne varie que de quelques dB sur les 20 MHz ;
%  - un canal fictif de memes retards mais de puissances egales, donc beaucoup
%    plus selectif en frequence, pour voir l'entrelaceur a l'oeuvre.
clear; close all;
addpath('fonctions');

%% Parametres
p          = parametres_wifi();
p_selectif = p;
p_selectif.puissances_dB = zeros(1, 9);
canaux     = {p, p_selectif};
nom_canal  = {'TGn Model B', 'canal tres selectif'};
snr_vec    = {0:3:24, 0:2:14};      % Eb/N0 en dB pour chaque canal
paquets    = [8000 4000];           % un tirage du canal par paquet

code       = configuration_code('7', 1/2);
nb_bits    = p.Nsym * p.Ncbps * code.R - code.memoire;
positions  = permutation_entrelaceur(p.Ncbps, p.Nbpsc);

%% Simulation
teb = cell(1, 2);
for canal = 1:2
    snr     = snr_vec{canal};
    nb_paquets = paquets(canal);
    erreurs = zeros(2, length(snr));        % ligne 1 : sans, ligne 2 : avec
    for i = 1:length(snr)
        for paquet = 1:nb_paquets
            h    = canal_tgn(canaux{canal});
            bits = randi([0 1], nb_bits, 1);
            bits_codes = codage_convolutif(bits, code);

            % Sans entrelacement
            llr = transmission_ofdm(bits_codes, h, code.R, snr(i), p);
            bits_decodes  = decodage_convolutif(llr, code, 'soft');
            erreurs(1, i) = erreurs(1, i) + sum(bits_decodes ~= bits);

            % Avec entrelacement : une colonne = un symbole OFDM
            blocs = reshape(bits_codes, p.Ncbps, []);
            entrelaces = zeros(size(blocs));
            entrelaces(positions, :) = blocs;
            llr = transmission_ofdm(entrelaces(:), h, code.R, snr(i), p);
            llr = reshape(llr, p.Ncbps, []);
            llr = llr(positions, :);        % desentrelacement
            bits_decodes  = decodage_convolutif(llr(:), code, 'soft');
            erreurs(2, i) = erreurs(2, i) + sum(bits_decodes ~= bits);
        end
        fprintf('%s, Eb/N0 = %2d dB termine\n', nom_canal{canal}, snr(i));
    end
    teb{canal} = erreurs / (nb_bits * nb_paquets);
end

%% Courbes
for canal = 1:2
    figure;
    semilogy(snr_vec{canal}, teb{canal}(1,:), 'b-s', ...
             snr_vec{canal}, teb{canal}(2,:), 'r-o', 'LineWidth', 1.2);
    grid on; ylim([1e-5 1]); xlabel('E_b/N_0 (dB)'); ylabel('TEB');
    title(['Code (7,1/2) soft, effet des entrelaceurs, ' nom_canal{canal}]);
    legend('Sans entrelacement', 'Avec entrelacement', 'Location', 'southwest');
end
