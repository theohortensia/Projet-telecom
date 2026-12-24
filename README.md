# Projet télécom : couche physique WiFi IEEE 802.11a

Simulation MATLAB de la chaîne OFDM du WiFi 802.11a (sujet : `PROJET_2A-8.pdf`), en QPSK, sur canal AWGN et sur canal multitrajets TGn Model B.

## Lancer les scripts

Il faut MATLAB R2021b ou plus récent avec la Communications Toolbox. Placez-vous dans le dossier du dépôt, puis lancez le script de la partie voulue. Chaque script est indépendant, sauf `comparaison`.

| Partie du sujet | Script | Ce qu'il trace |
|---|---|---|
| BE préparatoire | `projetofdm` | Rappels OFDM : préfixe cyclique, égalisation |
| 3 | `Canal_AWGN` | TEB simulé et théorique sur AWGN |
| 4 | `Canal_Wifi` | TEB avec ZFE et MMSE, réponse du canal, constellations |
| 5 | `wifi_code_convolutif` | Codes (3,1/2) et (7,1/2), hard et soft, puis poinçonnage 2/3 et 3/4 |
| 6 | `wifi_entrelaceurs` | Effet des entrelaceurs |
| 7 | `wifi_estimation_canal` | Canal connu ou estimé par les 4 pilotes |
| 8 | `wifi_ldpc` | LDPC et code convolutif, quatre algorithmes de décodage |
| Synthèse | `comparaison` | Toutes les chaînes, à partir des fichiers `teb_*.mat` |

Pour un essai rapide, réduisez le nombre de paquets en début de script. Les fonctions communes sont dans `fonctions/`, et les courbes obtenues dans `figures/`. Le rapport est dans `rapport/` (`latexmk -pdf rapport.tex` pour le recompiler).

## Hypothèses

- **Porteuses** : 64 porteuses, 48 de données aux positions de la norme, 4 pilotes en ±7 et ±21 (à 0 jusqu'à la partie 7), les autres à 0. Préfixe cyclique de 16 échantillons, Fe = 20 MHz.
- **Bruit** : formule du sujet, avec le rendement R du code en plus : `Pne = N/Nu * P / (2 R log2(M) Eb/N0)`. `P` est mesurée sur le signal émis. La mesurer après le canal compenserait les évanouissements et donnerait un TEB trop bon.
- **Eb/N0** : comme dans le sujet, l'énergie du préfixe cyclique n'est pas comptée. Celle des pilotes ne l'est pas non plus (0,35 dB).
- **Canal** : constant pendant un paquet de 27 symboles OFDM (108 µs), retiré au hasard à chaque paquet.
- **Paquet** : 2592 bits codés, soit exactement 4 mots de code LDPC de 648 bits.

## Vérification

Les scripts ont été exécutés de bout en bout sous GNU Octave 8.4, pas sous MATLAB. Octave n'a pas `vitdec`, le poinçonnage de `convenc` ni les fonctions `ldpc*` : elles ont été remplacées pour l'essai par des équivalents. Les courbes de `figures/` viennent de cette exécution.

- Sans code, le TEB suit la théorie QPSK sur AWGN (0 à 9 dB) et sur Rayleigh (0 à 30 dB).
- Sur TGn B, les points codés sous 10⁻³ reposent sur peu de tirages en erreur et restent bruités.

## Remarque sur l'entrelaceur

La formule de la section 2.3 du sujet, identique à celle de la norme, écarte deux bits consécutifs de Ncbps/16 positions, soit 12 en 16-QAM (3 porteuses). Le texte et la figure 6 décrivent un écart de 16. Le code suit la formule.
