%% Partie 7 : estimation du canal avec les 4 porteuses pilotes
% Compare le canal connu a deux estimations, sans code puis avec le code
% (7,1/2) soft et les entrelaceurs :
%  - estimation refaite a chaque symbole OFDM ;
%  - estimation moyennee sur les symboles du paquet (canal constant).
clear; close all;
addpath('fonctions');

%% Parametres
p          = parametres_wifi();
snr_vec    = 0:3:30;            % Eb/N0 en dB
nb_paquets = 3000;              % un tirage du canal par paquet
Nactives   = p.Nu + 4;          % porteuses non nulles, pilotes compris
nb_codes   = p.Nsym * p.Ncbps;

code       = configuration_code('7', 1/2);
nb_bits    = nb_codes * code.R - code.memoire;
positions  = permutation_entrelaceur(p.Ncbps, p.Nbpsc);
pilotes    = sequence_pilotes(p.Nsym);      % connus du recepteur

%% Simulation
% Lignes : 1 canal connu, 2 estime par symbole, 3 estime puis moyenne
teb_sans_code = zeros(3, length(snr_vec));
teb_avec_code = zeros(3, length(snr_vec));
for i = 1:length(snr_vec)
    for paquet = 1:nb_paquets
        h = canal_tgn(p);
        for avec_code = 0:1
            % Emission
            if avec_code
                R    = code.R;
                bits = randi([0 1], nb_bits, 1);
                blocs = reshape(codage_convolutif(bits, code), p.Ncbps, []);
                emis  = zeros(size(blocs));
                emis(positions, :) = blocs;             % entrelacement
            else
                R    = 1;
                bits = randi([0 1], nb_codes, 1);
                emis = bits;
            end
            signal = ofdm_modulation(mapping_qpsk(emis(:)), p, pilotes);
            [y, sigma2] = ajouter_bruit(filter(h, 1, signal), signal, ...
                                        Nactives, R, snr_vec(i), p);
            Y = ofdm_demodulation(y, p);

            % Canal connu
            H = fft(h(:), p.N);
            H_connu = repmat(H(p.pos_donnees), 1, p.Nsym);

            % Estimation aux porteuses pilotes, puis interpolation lineaire
            % entre pilotes (extrapolation au-dela de -21 et 21)
            H_pilotes = Y(p.pos_pilotes, :) ./ pilotes;
            H_symbole = interp1(p.porteuses_pilotes.', H_pilotes, ...
                                p.porteuses_donnees.', 'linear', 'extrap');
            H_moyen   = repmat(mean(H_symbole, 2), 1, p.Nsym);

            % Reception avec chacun des trois canaux
            H_recepteur = {H_connu, H_symbole, H_moyen};
            for c = 1:3
                llr = llr_qpsk(Y(p.pos_donnees, :), H_recepteur{c}, sigma2);
                if avec_code
                    llr = reshape(llr, p.Ncbps, []);
                    llr = llr(positions, :);            % desentrelacement
                    bits_recus = decodage_convolutif(llr(:), code, 'soft');
                    teb_avec_code(c, i) = teb_avec_code(c, i) + mean(bits_recus ~= bits);
                else
                    bits_recus = llr < 0;
                    teb_sans_code(c, i) = teb_sans_code(c, i) + mean(bits_recus ~= bits);
                end
            end
        end
    end
    fprintf('Eb/N0 = %2d dB termine\n', snr_vec(i));
end
teb_sans_code = teb_sans_code / nb_paquets;
teb_avec_code = teb_avec_code / nb_paquets;

%% Courbes
teb    = {teb_sans_code, teb_avec_code};
titres = {'sans code', 'code (7,1/2) soft et entrelaceurs'};
for f = 1:2
    figure;
    semilogy(snr_vec, teb{f}(1,:), 'k-o', snr_vec, teb{f}(2,:), 'r-s', ...
             snr_vec, teb{f}(3,:), 'b-d', 'LineWidth', 1.2);
    grid on; ylim([1e-5 1]); xlabel('E_b/N_0 (dB)'); ylabel('TEB');
    title(['Estimation du canal par pilotes, ' titres{f}]);
    legend('Canal connu', 'Estime a chaque symbole OFDM', ...
           'Estime et moyenne sur le paquet', 'Location', 'southwest');
end

%% Exemple d'estimation a 15 dB
h = canal_tgn(p);
signal = ofdm_modulation(mapping_qpsk(randi([0 1], nb_codes, 1)), p, pilotes);
y = ajouter_bruit(filter(h, 1, signal), signal, Nactives, 1, 15, p);
Y = ofdm_demodulation(y, p);
H = fft(h(:), p.N);
H_pilotes = Y(p.pos_pilotes, :) ./ pilotes;
H_symbole = interp1(p.porteuses_pilotes.', H_pilotes, p.porteuses_donnees.', ...
                    'linear', 'extrap');
figure;
plot(p.porteuses_donnees, abs(H(p.pos_donnees)), 'k-', ...
     p.porteuses_donnees, abs(H_symbole(:,1)), 'r--', ...
     p.porteuses_donnees, abs(mean(H_symbole, 2)), 'b-', ...
     p.porteuses_pilotes, abs(H_pilotes(:,1)), 'rs', 'LineWidth', 1.2);
grid on; xlabel('Indice de porteuse'); ylabel('|H(k)|');
title('Un canal TGn B et ses estimations, E_b/N_0 = 15 dB');
legend('Canal reel', 'Estime sur un symbole', 'Estime et moyenne sur le paquet', ...
       'Mesures aux pilotes (un symbole)', 'Location', 'best');
