close all
clear all
% PARAMETRES GENERAUX
    N = 16;                     % Nombre de porteuses
    n = 1600;                   % Nombre de points          

% Information binaire
    bits = randi([0, 1], n, 1);

% Mapping BPSK 
    bpsk_symbols = pskmod(bits, 2); 

% Remise en forme du signal pour N porteuses
    symbols_OFDM = reshape(bpsk_symbols, N, n/N);

% Generation du signal OFDM 
    signal_sous_forme_matricielle = ifft(symbols_OFDM,N);
    signal = reshape(signal_sous_forme_matricielle, 1, []);

%Calcul de la DSP
    %1 porteuse
        % Estimation par périodogramme de Welch
            symbols_OFDM1 = symbols_OFDM;
            symbols_OFDM1(2:N,:) = 0;
            signal_sous_forme_matricielle1 = ifft(symbols_OFDM1,N);
            signal1 = reshape(signal_sous_forme_matricielle1, 1, []);
            [Sx1,f11] = pwelch(signal1,[],[],[],1);
            %Tracés
                f1 = figure;
                plot(f11*N, 10*log10(Sx1));
                xlabel('Fréquence (Hz)');                   % Un seul pic, logique car on a qu'une porteuse
                ylabel('S_x(n)');

    %2 porteuse
        % Estimation par périodogramme de Welch
            symbols_OFDM2 = symbols_OFDM;
            symbols_OFDM2(2:10,:) = 0;
            symbols_OFDM2(12:N,:) = 0;
            signal_sous_forme_matricielle2 = ifft(symbols_OFDM2,N);
            signal2 = reshape(signal_sous_forme_matricielle2, 1, []);
            [Sx2,f22] = pwelch(signal2,[],[],[],1);
            %Tracés
                f2 = figure;
                plot(f22*N, 10*log10(Sx2));
                xlabel('Fréquence (Hz)');                   % Deux pics en 1 et 11, logique car on a les porteuses 1 et 11
                ylabel('S_x(n)');

    %8 porteuse
        % Estimation par périodogramme de Welch
            symbols_OFDM8 = symbols_OFDM;
            symbols_OFDM8(1:5,:) = 0;
            symbols_OFDM8(N-4:N,:) = 0;
            signal_sous_forme_matricielle8 = ifft(symbols_OFDM8,N);
            signal8 = reshape(signal_sous_forme_matricielle8, 1, []);
            [Sx8,f88] = pwelch(signal8,[],[],[],1);
            %Tracés
                f8 = figure;
                plot(f88*N, 10*log10(Sx8));
                xlabel('Fréquence (Hz)');                   % L'ensemble des porteuses de 5 à 11 sont utilisés
                ylabel('S_x(n)');


%Canal
    hc = (randn(1,3) + 1j*randn(1,3));
    signal_recu = filter(hc, 1, signal);

%module et phase de la réponse en fréquence
    Hc = fft(hc, N);
    f = linspace(1,N,N);
    %trace
        figure;
        subplot(2,1,1);
        plot(f, 20*log10(abs(Hc)));
        grid on;
        xlabel('Fréquence (Hz)');
        ylabel('Module');
        
        subplot(2,1,2);
        plot(f, rad2deg(angle(Hc)));
        grid on;
        xlabel('Fréquence (Hz)');
        ylabel('Phase (degrés)');


% Remise en forme du signal pour N porteuses
    signal_recu_matrice = reshape(signal_recu, N, n/N);

%Calcul de la DSP en sorti
    %1 porteuse
        % Estimation par périodogramme de Welch
            signal_recu_matrice1 = signal_recu_matrice(2:N,:);
            signal_canal1 = reshape(signal_recu_matrice1, 1, []);
            [Sx_1,f_1] = pwelch(signal_canal1,[],[],[],1);
            %Tracés
                f5 = figure;
                plot(f_1*N, 10*log10(Sx_1));
                xlabel('Fréquence (Hz)');
                ylabel('S_x(n)');

    %2 porteuse
        % Estimation par périodogramme de Welch
            signal_recu_matrice2 = signal_recu_matrice(3:N,:);
            signal_canal2 = reshape(signal_recu_matrice2, 1, []);
            [Sx_2,f_2] = pwelch(signal_canal2,[],[],[],1);
            %Tracés
                f6 = figure;
                plot(f_2*N, 10*log10(Sx_2));
                xlabel('Fréquence (Hz)');
                ylabel('S_x(n)');

    %8 porteuse
        % Estimation par périodogramme de Welch
            signal_recu_matrice8 = signal_recu_matrice(5:N-4,:);
            signal_canal8 = reshape(signal_recu_matrice8, 1, []);
            [Sx_8,f_8] = pwelch(signal_canal8,[],[],[],1);
            %Tracés
                f7 = figure;
                plot(f_8*N, 10*log10(Sx_8));
                xlabel('Fréquence (Hz)');
                ylabel('S_x(n)');

%FFT
    symbole_recu_matrice = fft(signal_recu_matrice);

%Demodulation
    symbole_recu = reshape(symbole_recu_matrice, n, []);
    bits_recu = pskdemod(symbole_recu, 2);

%constellation
    symbole_recu_porteuse11 = symbole_recu_matrice(11,:);
    scatterplot(symbole_recu_porteuse11)

%TEB
    nb_erreurs = sum(bits ~= bits_recu);
    teb = nb_erreurs / n;
    fprintf(' TEB = %d', teb);

% Avec intervalle de garde
% Mapping BPSK 
    bpsk_symbols = pskmod(bits, 2);

% Remise en forme du signal pour N porteuses
    symbols_OFDM = reshape(bpsk_symbols, N, n/N);

% Generation du signal OFDM 
    signal_sous_forme_matricielle = ifft(symbols_OFDM,N);
    signal_avec_intervalle = [zeros(2,n/N);signal_sous_forme_matricielle];
    signal = reshape(signal_avec_intervalle, 1, []);

%Canal
    signal_recu = filter(hc, 1, signal);

% Remise en forme du signal pour N porteuses
    signal_recu_matrice = reshape(signal_recu, N+2, []);
    signal_recu_matrice = signal_recu_matrice(3:end,:);

%FFT
    symbole_recu_matrice = fft(signal_recu_matrice);

%Demodulation
    symbole_recu = reshape(symbole_recu_matrice, n, []);
    bits_recu = pskdemod(symbole_recu, 2);

%constellation
    symbole_recu_porteuse11 =symbole_recu_matrice(11,:);
    scatterplot(symbole_recu_porteuse11)                                   % avec intervalle les points sont plus concentrés

%TEB
    nb_erreurs = sum(bits ~= bits_recu());
    teb = nb_erreurs / n;
    fprintf(' TEB = %d', teb);

% Avec prefice cyclique
% Mapping BPSK 
    bpsk_symbols = pskmod(bits, 2); 

% Remise en forme du signal pour N porteuses
    symbols_OFDM = reshape(bpsk_symbols, N, n/N);

% Generation du signal OFDM 
    signal_sous_forme_matricielle = ifft(symbols_OFDM,N);
    signal_avec_intervalle = [signal_sous_forme_matricielle(N-1:end,:);signal_sous_forme_matricielle];
    signal = reshape(signal_avec_intervalle, 1, []);

%Canal
    signal_recu = filter(hc, 1, signal);

% Remise en forme du signal pour N porteuses
    signal_recu_matrice = reshape(signal_recu, N+2, []);
    signal_recu_matrice = signal_recu_matrice(3:end,:);

%FFT
    symbole_recu_matrice = fft(signal_recu_matrice);

%Demodulation
    symbole_recu = reshape(symbole_recu_matrice, n, []);
    bits_recu = pskdemod(symbole_recu, 2);

%constellation
    symbole_recu_porteuse11 = symbole_recu_matrice(11,:);
    scatterplot(symbole_recu_porteuse11)                                   % avec prefixe cyclique on n'a plus qu'un seul point
    figure
    plot(symbole_recu_porteuse11,'+')                                      % les points coincide
    hold on
    plot(Hc(11),'ro')

%TEB
    nb_erreurs = sum(bits ~= bits_recu());
    teb = nb_erreurs / n;
    fprintf(' TEB = %d', teb);

% Avec préfixe cyclique et égalisation
% Mapping BPSK 
    bpsk_symbols = pskmod(bits, 2); 

% Remise en forme du signal pour N porteuses
    symbols_OFDM = reshape(bpsk_symbols, N, n/N);

% Generation du signal OFDM 
    signal_sous_forme_matricielle = ifft(symbols_OFDM,N);
    signal_avec_intervalle = [signal_sous_forme_matricielle(N-1:end,:);signal_sous_forme_matricielle];
    signal = reshape(signal_avec_intervalle, 1, []);

%Canal
    signal_recu = filter(hc, 1, signal);

% Remise en forme du signal pour N porteuses
    signal_recu_matrice = reshape(signal_recu, N+2, []);
    signal_recu_matrice = signal_recu_matrice(3:end,:);

%FFT
    symbole_recu_matrice = fft(signal_recu_matrice);

%Egaliseur ZFE
    H    = fft(hc, N).';
    Heg  = 1 ./ H;
    symbole_egalise = symbole_recu_matrice .* Heg;

%Demodulation
    symbole_recu = reshape(symbole_egalise, n, []);
    bits_recu = pskdemod(symbole_recu, 2);

%constellation
    symbole_recu_porteuse11 = symbole_egalise(11,:);
    scatterplot(symbole_recu_porteuse11)                                   % Le point est maintenant sur l'axe

%TEB
    nb_erreurs = sum(bits ~= bits_recu());
    teb = nb_erreurs / n;
    fprintf(' TEB = %d', teb);
