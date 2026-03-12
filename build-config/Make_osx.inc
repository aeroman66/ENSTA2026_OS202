# Prefer Homebrew (Apple Silicon) if present, else Intel paths
HOMEBREW_PREFIX := $(shell brew --prefix 2>/dev/null || echo /usr/local)
LLVM_PREFIX   := $(HOMEBREW_PREFIX)/opt/llvm
LIBOMP_PREFIX := $(HOMEBREW_PREFIX)/opt/libomp
SDL2_PREFIX   := $(HOMEBREW_PREFIX)/opt/sdl2
# Do not use Xcode toolchain to avoid license prompt
MPICXX = mpic++ -I$(SDL2_PREFIX)/include $(SDL_CFLAGS)

export PATH := /usr/bin:/bin:/usr/sbin:/sbin:$(HOMEBREW_PREFIX)/bin:$(PATH)

SDL_CFLAGS = $(shell $(SDL2_PREFIX)/bin/sdl2-config --cflags 2>/dev/null)
SDL_LIBS   = $(shell $(SDL2_PREFIX)/bin/sdl2-config --libs 2>/dev/null)

CC  = $(LLVM_PREFIX)/bin/clang   -fopenmp -I$(LIBOMP_PREFIX)/include -I$(SDL2_PREFIX)/include $(SDL_CFLAGS)
CXX = $(LLVM_PREFIX)/bin/clang++ -fopenmp -I$(LIBOMP_PREFIX)/include -I$(SDL2_PREFIX)/include $(SDL_CFLAGS)

LIB = -L$(LIBOMP_PREFIX)/lib -Wl,-rpath,$(LIBOMP_PREFIX)/lib $(SDL_LIBS) -lpthread