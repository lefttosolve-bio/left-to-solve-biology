# Biology result: hp-2d-square-benchmark-100mers — optimalite certifiee de S85 (C = 53)

## Revendication
Pour la sequence S85 (85 billes, 59 H, 49 liaisons chaine H-H), le nombre maximal de contacts H-H non chaines d'un pli 2D auto-evitant est exactement 53, soit une energie optimale E = -53. run.py imprime en derniere ligne {"interval": ["53", "53"]}.

## Temoin (borne inferieure, C >= 53)
Le pli explicite MOVES (84 mouvements) realise 53 contacts : auto-evitement verifie par assertion, A = 102 paires de cellules H adjacentes (comptage (x+1,y) et (x,y+1)), b = 49 liaisons chaine, C = A - b = 53. Boite englobante des H : 9 x 7.

## Preuve de borne superieure (C <= 53)
Pour tout pli, C = A - b avec A = paires adjacentes de cellules H et b fixe. Le perimetre p de l'union des m = 59 cellules H verifie p >= 2(w+h) ou (w,h) est la boite englobante (chaque colonne contribue au moins deux aretes horizontales de bord distinctes, idem pour les lignes), et w*h >= m, donc w+h >= 16 (7*8 = 56 < 59, 8*8 = 64 >= 59 avec 8+8 = 16 ; minimum atteint pour w+h = 16). Ainsi p >= 32. Or p = 4m - 2A, d'ou A <= (4*59 - 32)/2 = 102, et C = A - 49 <= 53. Le temoin atteint la borne : C_max(S85) = 53 est certifie.

## Methode et analyse d'erreur
Arithmetique entiere exacte (Python stdlib, aucun flottant, aucune approximation). Aucune marge d'erreur : les deux bornes encadrent C entre 53 et 53. run.py verifie en outre l'auto-evitement du temoin par assertion et la coherence w*h >= m. Contrat : Python 3.12, stdlib seul, sans acces reseau, 1 coeur, execution en quelques millisecondes (limite 10 min / 2 Go largement respectee).
