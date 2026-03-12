# Projet ACO

Ce dépôt contient un projet d'optimisation par colonie de fourmis sur un paysage fractal 2D, avec plusieurs variantes d'implémentation :

- `OOP` : version de base orientée objet
- `SoA` : version vectorisée en structure of arrays
- `OpenMP` : version parallèle en mémoire partagée construite sur SoA
- `MPI` : version en mémoire distribuée avec carte de phéromones répliquée

## Arborescence Du Projet

```text
ProjetFinal/
├── Makefile
├── run.sh
├── README.md
├── Rapport.md
├── Rapport.pdf
├── export_rapport.html
├── build-config/
│   ├── Make_osx.inc
│   ├── Make_linux.inc
│   └── Make_msys2.inc
├── cpp/
│   ├── ant.cpp
│   ├── fractal_land.cpp
│   ├── renderer.cpp
│   ├── window.cpp
│   ├── ant_simu_oop.cpp
│   ├── ant_simu_soa.cpp
│   ├── ant_simu_openmp.cpp
│   └── ant_simu_mpi.cpp
├── include/
│   ├── ant.hpp
│   ├── basic_types.hpp
│   ├── fractal_land.hpp
│   ├── pheronome.hpp
│   ├── rand_generator.hpp
│   ├── renderer.hpp
│   └── window.hpp
├── output/
│   ├── baseline_5000ants.txt
│   ├── scaling_ants.txt
│   ├── oop.txt
│   ├── soa.txt
│   ├── omp_ants_scaling_5000.txt
│   ├── omp_ants_scaling_1000.txt
│   ├── omp_evap_scaling_5000ants_v2.txt
│   ├── omp_evap_scaling_1000ants_v2.txt
│   ├── mpi_scaling_5000ants.txt
│   └── ... autres fichiers de mesure
└── build/
    ├── ant_simu.exe
    ├── ant_simu_mpi.exe
    └── ... fichiers objets générés par `make`
```

## Fichiers Principaux

- `cpp/ant_simu_oop.cpp` : simulation de référence orientée objet.
- `cpp/ant_simu_soa.cpp` : version SoA séquentielle.
- `cpp/ant_simu_openmp.cpp` : exécutable avec support OpenMP. Il peut exécuter les modes OOP, SoA ou SoA+OpenMP via les options en ligne de commande.
- `cpp/ant_simu_mpi.cpp` : implémentation MPI avec cartes de phéromones répliquées et réductions collectives.
- `include/` : en-têtes partagés pour les types de base, les fourmis, les phéromones, le rendu, la génération aléatoire et la génération du terrain.
- `output/` : sorties de benchmarks et fichiers de mesures utilisés dans le rapport.
- `Rapport.md` et `docs/Rapport.pdf` : rapport rédigé et sa version exportée en PDF.

## Compilation

Le `Makefile` courant est configuré pour macOS par défaut :

```make
include build-config/Make_osx.inc
```

Si vous êtes sur Linux ou MSYS2, il faut changer le fichier de configuration inclus en haut du `Makefile`.

### Compiler L'exécutable Principal

```bash
make all
```

Cela génère :

- `build/ant_simu.exe`

### Compiler L'exécutable MPI

```bash
make build/ant_simu_mpi.exe
```

Cela génère :

- `build/ant_simu_mpi.exe`

### Nettoyer Les Fichiers Générés

```bash
make clean
```

## Exécution

Toutes les commandes ci-dessous doivent être lancées depuis la racine du projet.

### 1. Mode OOP

```bash
./build/ant_simu.exe --nogui --algo oop --steps 1000
```

### 2. Mode SoA Séquentiel

```bash
./build/ant_simu.exe --nogui --algo soa --steps 1000
```

### 3. Mode OpenMP

```bash
./build/ant_simu.exe --nogui --algo soa --omp-ants --steps 1000
```

Pour contrôler le nombre de threads OpenMP :

```bash
OMP_NUM_THREADS=8 ./build/ant_simu.exe --nogui --algo soa --omp-ants --steps 1000
```

### 4. Mode MPI

```bash
mpirun -np 2 ./build/ant_simu_mpi.exe --nogui --steps 1000
```

Exemple avec 4 processus :

```bash
mpirun -np 4 ./build/ant_simu_mpi.exe --nogui --steps 1000
```

## Options D'exécution Utiles

Les exécutables prennent en charge les options communes suivantes :

- `--nogui` : désactive le rendu SDL et lance le programme en mode calcul seul
- `--steps N` : exécute exactement `N` itérations
- `--warmup W` : ignore les `W` premières itérations dans les mesures
- `--print-every K` : affiche les temps moyens toutes les `K` itérations mesurées
- `--ants A` : fixe le nombre de fourmis
- `--seed S` : fixe la graine aléatoire
- `--eps E` : fixe le coefficient d'exploration
- `--alpha A` : fixe le coefficient de mise à jour des phéromones
- `--beta B` : fixe le coefficient d'évaporation

Options spécifiques à OpenMP :

- `--algo soa` : sélectionne la représentation SoA
- `--omp-ants` : active la parallélisation OpenMP de la boucle des fourmis

## Démarrage Rapide

Compiler et lancer un test OpenMP court :

```bash
make all
./build/ant_simu.exe --nogui --algo soa --omp-ants --steps 100
```

Compiler et lancer un test MPI court :

```bash
make build/ant_simu_mpi.exe
mpirun -np 2 ./build/ant_simu_mpi.exe --nogui --steps 100
```

## Remarques

- `run.sh` fournit un exemple simple de compilation puis d'exécution pour l'exécutable principal.
- L'exécutable OpenMP est la cible par défaut construite par `make all`.
- L'exécutable MPI est compilé séparément.
- Dans l'implémentation actuelle, le mode SoA nécessite `--nogui`.

