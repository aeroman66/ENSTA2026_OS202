# Rapport de Projet

## Optimisation par colonie de fourmis sur un paysage fractal

<p>
<strong>Membres :</strong> <code>ZHANG Xiao, YE Heng</code><br/>
<strong>Cours :</strong> <code>OS02</code><br/>
<strong>Date :</strong> <code>11/03/2026</code>
</p>

## 1. Introduction

Ce projet porte sur l'optimisation d'un algorithme de colonie de fourmis (ACO, Ant Colony Optimization) appliqué au problème de fourragement sur un paysage fractal. L'objectif est double. D'une part, il s'agit d'implémenter une simulation d'agents réactifs simples capables de converger vers un chemin efficace entre une fourmiliere et une source de nourriture. D'autre part, il s'agit d'étudier plusieurs stratégies d'optimisation et de parallélisation, en particulier la vectorisation des données, OpenMP en mémoire partagée et MPI en mémoire distribuée.

Le sujet fourni dans `README.md` demande explicitement :

- une version de base permettant de simuler le comportement des fourmis sur un terrain 2D ;
- une mesure du temps passé dans les principales parties du calcul ;
- une vectorisation des données ;
- une parallélisation OpenMP ;
- une étude de parallélisation MPI, ainsi qu'une discussion d'une deuxième stratégie par decomposition de domaine.

Le présent rapport décrit le modèle, les choix d'implémentation, puis analyse les performances obtenues à partir des mesures présentes dans le dossier `output/`.

## 2. Modele simulé

Le modèle considère une grille 2D dont chaque case represente un coût de deplacement compris entre 0 et 1. Le terrain n'est pas uniforme : il est génère sous forme de paysage fractal, puis normalisé. Une zone claire correspond à une zone plus coûteuse à traverser.

Les étapes de calcul spécifiques sont décrites dans le `README.md`, donc nous n’entrerons pas dans les détails ici.

Les principaux paramètres du modèle sont :

- le nombre de fourmis `m` ;
- le coefficient d'exploration `eps` ;
- le coefficient `alpha` intervenant dans la mise à jour des phéromones ;
- le coefficient d'évaporation `beta`.

Dans les expériences présentés ici, les valeurs par défaut du code sont :

- `m = 5000` ;
- `eps = 0.8` ;
- `alpha = 0.7` ;
- `beta = 0.999`.

## 3. Organisation du projet et implementations

Le projet contient plusieurs variantes de l'algorithme.

### 3.1 Version orientée objet

La version de base repose sur une représentation orientée objet dans laquelle chaque fourmi est manipulée comme un objet distinct. Cette version est la plus simple conceptuellement et sert de référence pour les comparaisons.

### 3.2 Version vectorisée SoA

La premiere optimisation consiste a remplacer l'organisation orientée objet par une representation de type Structure of Arrays (SoA). Les positions, etats et graines aleatoires des fourmis sont stockés dans des tableaux séparés. Cette approche améliore la localité memoire et réduit le coût d'accès aux données.

### 3.3 Version OpenMP

La version OpenMP parallélise la boucle de traitement des fourmis dans la version SoA. Le code utilise des buffers locaux par thread pour accumuler les mises à jour de phéromones, puis effectue une fusion déterministe par maximum. Cette stratégie permet de parallelliser la partie dominante du calcul tout en gardant un résultat cohérent.

### 3.4 Version MPI

La version MPI implémente la première stratégie proposée dans le sujet :

- chaque processus possède une copie complète du terrain et des cartes de phéromones ;
- les fourmis sont réparties entre les processus ;
- a chaque itération, les phéromones sont fusionnées globalement avec `MPI_Allreduce(..., MPI_MAX)` ;
- le compteur de nourriture est fusionné avec `MPI_Allreduce(..., MPI_SUM)`.

Cette stratégie est simple à programmer, mais elle implique un coût de communication important puisque l'ensemble des cartes de phéromones doit être réduit à chaque pas de temps.

## 4. Protocole expérimental

Les mesures ont été réalisées en mode sans interface graphique afin de ne pas mélanger le coût du rendu avec le coût du calcul. Les temps affichés dans les fichiers de résultat distinguent :

- `ants` : le temps de mise à jour/déplacement des fourmis ;
- `evap` : le temps d'evaporation des phéromones ;
- `update` : le coût des opérations annexes de mise à jour ;
- `reduce` : uniquement pour MPI, le temps passé dans les réductions collectives ;
- `total` : le temps total par itération.

Pour chaque configuration, plusieurs fenêtres de mesure ont été produites, puis on considère ici leur moyenne.

## 5. Analyse des resultats

### 5.1 Baseline : identification du goulot d'étranglement

Le fichier `baseline_5000ants.txt` donne les valeurs moyennes suivantes pour 5000 fourmis :

<table align="center">
<tr>
<th>Configuration</th>
<th>ants (s)</th>
<th>evap (s)</th>
<th>update (s)</th>
<th>total (s)</th>
</tr>
<tr>
<td>Baseline 5000 fourmis</td>
<td>0.000888</td>
<td>0.000281</td>
<td>0.000004</td>
<td>0.001173</td>
</tr>
</table>

Le diagramme suivant montre la répartition du temps dans cette configuration de référence :

<p align="center">
  <img src="docs/figures/figure0_baseline_pie.png" alt="Repartition du temps dans la baseline" width="430"/>
</p>

*Figure 0. Répartition du temps dans la configuration baseline à 5000 fourmis.*

On observe que la phase `ants` est déjà majoritaire, tandis que `update` est négligeable. L'evaporation reste visible, mais secondaire. Cela indique que l'effort d'optimisation doit porter en priorite sur l'avancee des fourmis.

### 5.2 Effet du nombre de fourmis

Le fichier `scaling_ants.txt` permet d'étudier l'effet du nombre de fourmis :

<table align="center">
<tr>
<th>Nombre de fourmis</th>
<th>ants (s)</th>
<th>evap (s)</th>
<th>total (s)</th>
</tr>
<tr>
<td>1000</td>
<td>0.000171</td>
<td>0.000266</td>
<td>0.000442</td>
</tr>
<tr>
<td>5000</td>
<td>0.000885</td>
<td>0.000278</td>
<td>0.001168</td>
</tr>
<tr>
<td>20000</td>
<td>0.003298</td>
<td>0.000285</td>
<td>0.003588</td>
</tr>
</table>

![Evolution du temps avec le nombre de fourmis](docs/figures/figure1_scaling_ants.png)

*Figure 1. Evolution des temps `ants`, `evap` et `total` en fonction du nombre de fourmis.*

L'evolution est très claire :

- le temps `ants` augmente fortement avec le nombre de fourmis, de façon presque lineaire ;
- le temps d'evaporation reste presque constant ;
- pour de grandes populations, le coût global est donc domine par le traitement des fourmis.

Ce résultat justifie directement les deux axes d'optimisation mis en avant dans le projet : vectoriser la representation des fourmis, puis paralleliser leur traitement.

### 5.3 Vectorisation : comparaison OOP / SoA

Les fichiers `oop.txt` et `soa.txt` comparent la version orientée objet et la version SoA.

<table align="center">
<tr>
<th>Version</th>
<th>ants (s)</th>
<th>evap (s)</th>
<th>total (s)</th>
<th>Speed-up total</th>
</tr>
<tr>
<td>OOP</td>
<td>0.000870</td>
<td>0.000175</td>
<td>0.001050</td>
<td>1.00x</td>
</tr>
<tr>
<td>SoA</td>
<td>0.000776</td>
<td>0.000177</td>
<td>0.000957</td>
<td>1.10x</td>
</tr>
</table>

Le gain sur la partie `ants` vaut environ `1.12x`, et le gain total environ `1.10x`. La version SoA apporte donc une amélioration moderée mais réelle, de l'ordre de $10 \%$.

Cette amélioration est cohérente avec l'objectif de la vectorisation :

- réduction des accès indirects ;
- meilleure localité mémoire ;
- données plus favorables au compilateur et aux parcours séquentiels.

Le gain reste toutefois limité car l'algorithme conserve une forte composante de contrôle et d'accès irréguliers due au comportement individuel des fourmis.

### 5.4 OpenMP : parallélisation de la boucle des fourmis

Les fichiers `omp_ants_scaling_5000.txt` et `omp_ants_scaling_1000.txt` montrent que la parallélisation de la boucle des fourmis est efficace pour les deux tailles de problème. Pour alléger la présentation, les deux séries de mesures sont placées côte à côte ci-dessous.

<table align="center">
<tr>
<td valign="top">
<table>
<tr><th colspan="3">Cas a 5000 fourmis</th></tr>
<tr><th>Threads</th><th>total (s)</th><th>Speed-up</th></tr>
<tr><td>1</td><td>0.001418</td><td>1.00x</td></tr>
<tr><td>2</td><td>0.001170</td><td>1.21x</td></tr>
<tr><td>4</td><td>0.000887</td><td>1.60x</td></tr>
<tr><td>8</td><td>0.000729</td><td>1.95x</td></tr>
<tr><td>16</td><td>0.000929</td><td>1.53x</td></tr>
</table>
</td>
<td valign="top">
<table>
<tr><th colspan="3">Cas a 1000 fourmis</th></tr>
<tr><th>Threads</th><th>total (s)</th><th>Speed-up</th></tr>
<tr><td>1</td><td>0.000409</td><td>1.00x</td></tr>
<tr><td>2</td><td>0.000339</td><td>1.21x</td></tr>
<tr><td>4</td><td>0.000251</td><td>1.63x</td></tr>
<tr><td>8</td><td>0.000211</td><td>1.94x</td></tr>
<tr><td>16</td><td>0.000209</td><td>1.96x</td></tr>
</table>
</td>
</tr>
</table>

Le meilleur résultat pour `5000` fourmis est obtenu avec `8` threads, avec un speed-up d'environ `1.95x`. Pour `1000` fourmis, le gain reste également net et atteint presque `1.96x` à `16` threads, même si sur une charge plus faible la variabilité expérimentale est plus sensible. Dans l'ensemble, cette section confirme que la parallélisation de la phase `ants` est l'optimisation OpenMP la plus rentable.

La dégradation observée au-delà du meilleur point, surtout sur le cas `5000` fourmis, s'explique classiquement par :

- le surcoût de synchronisation ;
- la contention mémoire ;
- le sur-abonnement des cœurs physiques ;
- le coût de fusion des buffers de phéromones.

![Speed-up OpenMP de la boucle des fourmis](docs/figures/figure2_openmp_ants.png)

*Figure 2. Speed-up obtenu avec OpenMP lors de la parallélisation de la boucle des fourmis.*

### 5.5 OpenMP : paralléliser seulement l'evaporation

Les fichiers `omp_evap_scaling_5000ants_v2.txt` et `omp_evap_scaling_1000ants_v2.txt` évaluent maintenant une stratégie plus limitée : ne paralléliser que l'évaporation des phéromones.

<table align="center">
<tr>
<td valign="top">
<table>
<tr><th colspan="3">Cas a 5000 fourmis</th></tr>
<tr><th>Threads</th><th>total (s)</th><th>Speed-up</th></tr>
<tr><td>1</td><td>0.001059</td><td>1.00x</td></tr>
<tr><td>2</td><td>0.001062</td><td>1.00x</td></tr>
<tr><td>4</td><td>0.001012</td><td>1.05x</td></tr>
<tr><td>8</td><td>0.001136</td><td>0.93x</td></tr>
<tr><td>16</td><td>0.001387</td><td>0.76x</td></tr>
</table>
</td>
<td valign="top">
<table>
<tr><th colspan="3">Cas a 1000 fourmis</th></tr>
<tr><th>Threads</th><th>total (s)</th><th>Speed-up</th></tr>
<tr><td>1</td><td>0.000346</td><td>1.00x</td></tr>
<tr><td>2</td><td>0.000324</td><td>1.07x</td></tr>
<tr><td>4</td><td>0.000266</td><td>1.30x</td></tr>
<tr><td>8</td><td>0.000246</td><td>1.40x</td></tr>
<tr><td>16</td><td>0.000333</td><td>1.04x</td></tr>
</table>
</td>
</tr>
</table>

![Speed-up OpenMP en paralleisant seulement l'evaporation](docs/figures/figure3_openmp_evap.png)

*Figure 3. Speed-up obtenu en parallélisant uniquement la phase d'évaporation des phéromones.*

Ces résultats montrent que paralléliser uniquement l'evaporation n'est pas suffisant pour accélérer fortement le programme. Sur le cas `5000` fourmis, le gain est presque nul puis devient négatif au-delà de `4` threads ; sur le cas `1000` fourmis, un léger bénéfice apparaît jusqu'à `8` threads, mais il reste nettement inférieur à celui obtenu en parallélisant la boucle des fourmis. La conclusion est donc nette : si l'on doit choisir une cible prioritaire pour OpenMP, il faut paralléliser la phase `ants`, et non la seule evaporation.

### 5.6 MPI : méthode 1 a carte repliquee

Le fichier `mpi_scaling_5000ants.txt` donne les moyennes suivantes :

<table align="center">
<tr>
<th>Processus</th>
<th>ants (s)</th>
<th>reduce (s)</th>
<th>evap (s)</th>
<th>total (s)</th>
<th>Speed-up</th>
</tr>
<tr>
<td>1</td>
<td>0.000979</td>
<td>0.000001</td>
<td>0.000236</td>
<td>0.001219</td>
<td>1.00x</td>
</tr>
<tr>
<td>2</td>
<td>0.000563</td>
<td>0.002022</td>
<td>0.000344</td>
<td>0.002932</td>
<td>0.42x</td>
</tr>
<tr>
<td>4</td>
<td>0.000446</td>
<td>0.004135</td>
<td>0.000780</td>
<td>0.005337</td>
<td>0.23x</td>
</tr>
<tr>
<td>8</td>
<td>0.000531</td>
<td>0.463751</td>
<td>0.002481</td>
<td>0.466546</td>
<td>0.00x</td>
</tr>
</table>

![MPI methode 1 : explosion du cout de reduction en echelle logarithmique](docs/figures/figure4_mpi_reduce.png)

*Figure 4. Evolution des composantes de temps avec MPI en echelle logarithmique : cette representation permet de comparer simultanément les cas `1`, `2`, `4` et `8` processus tout en montrant que le coût de `reduce` devient dominant lorsque le nombre de processus augmente.*

Le diagnostic est sans ambiguïté :

- le temps local `ants` diminue bien quand on passe de 1 a 2 puis 4, 8 processus ;
- mais le temps `reduce` explose et domine très rapidement le temps total ;
- à 8 processus, la réduction collective represente presque tout le coût.

Cette contre-performance est logique au vu de l'algorithme retenu. A chaque itération, il faut fusionner toute la carte de phéromones par `MPI_Allreduce(MPI_MAX)` sur une grande grille 2D a deux canaux. Le calcul local `ants` baisse bien quand on ajoute des processus, mais la réduction collective devient vite dominante : elle implique plusieurs phases de communication et de synchronisation, avec de gros volumes de données, ce qui sature la bande passante mémoire et amplifie l'attente sur le processus le plus lent. C'est ce qui explique la hausse brutale du temps total a `P=8`.

On observe ainsi une forte perte de passage à l'échelle. La méthode 1 est simple à implémenter et garantit un bon équilibrage des fourmis, mais elle ne passe pas a l'échelle à cause de la communication globale à chaque itération ; une décomposition de domaine, comme dans la méthode 2, est donc plus prometteuse pour obtenir une meilleure extensibilité.

## 6. Discussion

Les expériences permettent de degager plusieurs conclusions importantes.

### 6.1 Nature du goulot d'étranglement

Le goulot principal du programme est le traitement des fourmis. Ce résultat apparait a la fois dans la baseline et dans l'étude de scaling en nombre de fourmis. L'evaporation des phéromones est visible mais secondaire, et le temps `update` est faible.

### 6.2 Intérêt de la vectorisation

La vectorisation SoA apporte un gain modéré mais robuste. Elle constitue une bonne base pour les optimisations ulterieures car elle simplifie aussi la parallélisation OpenMP.

### 6.3 Intérêt d'OpenMP

La parallélisation OpenMP sur la boucle des fourmis est la meilleure optimisation pratique de ce projet. Elle offre un gain proche de `2x` sur la configuration a 5000 fourmis, avec un optimum autour de 8 threads. Cette approche est relativement simple à mettre en œuvre et reste bien adaptée a une machine multi-cœurs.

### 6.4 Limites de la méthode MPI retenue

La méthode MPI implementée valide bien l'analyse théorique du sujet : même si le calcul local se répartit, la fusion globale des phéromones par réduction collective est trop coûteuse. Cette expérience est donc intéressante pedagogiquement, car elle montre qu'une parallélisation distribuée naïve peut être nettement moins efficace qu'une parallélisation en mémoire partagee bien choisie.

## 7. Stratégie proposée pour la methode 2 MPI

Le sujet demande également de proposer une stratégie pour la deuxième méthode MPI, dans laquelle chaque processus ne gère qu'une sous-partie de la carte.

Une stratégie raisonnable serait la suivante :

1. décomposer la grille 2D en sous-domaines rectangulaires, un par processus ou par groupe de processus ;
2. stocker localement uniquement la portion du terrain et des phéromones correspondant au sous-domaine, ainsi qu'une bordure fantome ;
3. gérer localement les fourmis situées dans le sous-domaine ;
4. lorsqu'une fourmi traverse une frontière, la transferer au processus voisin ;
5. échanger regulièrement les halos de phéromones entre voisins immédiats au lieu de faire une réduction globale sur toute la carte ;
6. conserver une réduction globale uniquement pour quelques scalaires, comme le compteur total de nourriture.

Cette approche serait plus complexe à programmer, notamment pour gérer les migrations de fourmis et les échanges de bords. En revanche, elle réduirait fortement la quantité de données communiquées a chaque itération. Elle correspond donc mieux à une véritable stratégie de passage a l'échelle.

## 8. Conclusion

Ce projet montre qu'une simulation ACO sur paysage fractal peut être optimisée efficacement en combinant plusieurs niveaux d'optimisation.

- La version SoA apporte un premier gain d'environ 10 %.
- La parallélisation OpenMP de la boucle des fourmis fournit l'amélioration la plus significative, avec un speed-up proche de 2 sur la machine testée.
- La parallélisation MPI selon la méthode 1 se revelé en revanche inefficace à cause du coût très élevé des réductions globales.

D'un point de vue méthodologique, les résultats illustrent une idée classique en calcul haute performance : il ne suffit pas de distribuer le calcul, il faut aussi minimiser les communications et viser d'abord le véritable goulot d'étranglement.

## 9. Annexes : fichiers utilisés

Les analyses de ce rapport s'appuient principalement sur les fichiers suivants du dossier `output/` :

- `baseline_5000ants.txt`
- `scaling_ants.txt`
- `oop.txt`
- `soa.txt`
- `omp_ants_scaling_5000.txt`
- `omp_ants_scaling_1000.txt`
- `omp_evap_scaling_5000ants_v2.txt`
- `omp_evap_scaling_1000ants_v2.txt`
- `mpi_scaling_5000ants.txt`

