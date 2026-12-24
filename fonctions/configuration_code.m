function code = configuration_code(nom, R)
% Code convolutif et tout ce qu'il faut pour coder et decoder un paquet.
%   nom : '3' pour le code (3,1/2) de polynomes 5 et 7,
%         '7' pour le code (7,1/2) du WiFi, de polynomes 133 et 171
%   R   : rendement apres poinconnage, 1/2, 2/3 ou 3/4
    switch nom
        case '3'
            code.treillis = poly2trellis(3, [5 7]);
            L = 3;
        case '7'
            code.treillis = poly2trellis(7, [133 171]);
            L = 7;
    end
    code.memoire = L - 1;       % bits a 0 qui ramenent le treillis a l'etat 0
    code.R = R;

    % Poinconnage (figure 5 du sujet), dans l'ordre d'emission X0 Y0 X1 Y1...
    % La profondeur de retour augmente quand des bits sont supprimes : les
    % chemins du treillis mettent plus de temps a se separer.
    if abs(R - 1/2) < 1e-6
        code.motif = [1 1];             code.profondeur = 5*L;
    elseif abs(R - 2/3) < 1e-6
        code.motif = [1 1 1 0];         code.profondeur = 10*L;
    else
        code.motif = [1 1 1 0 0 1];     code.profondeur = 15*L;
    end
end
