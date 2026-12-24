function bits = decodage_convolutif(llr, code, type)
% Decodage de Viterbi. type : 'hard' ou 'soft'.
    if strcmp(type, 'hard')
        entree = double(llr < 0);       % decisions dures (distance de Hamming)
        mode   = 'hard';
    else
        entree = llr;                   % valeurs reelles, positives pour un bit 0
        mode   = 'unquant';
    end
    bits = vitdec(entree, code.treillis, code.profondeur, 'term', mode, code.motif);
    bits = bits(1:end-code.memoire);    % retrait des bits de fermeture
end
