
# PolyCovers

A polyomino of size N (an N-omino) is a set of N unit cells in the Euclidean 
  plane joined edge to edge.
An N-cover is an exact covering of the NxN grid by N N-ominoes (any mix 
  allowed).
A critical set of an N-cover is a subset of the cover which is uniquely
  completable to the cover and is minimal with respect to this property.

## Files

* fixed covers, N = 1 to 6, n1.fic to n6.fic
* free covers with symmetry group sizes, N = 1 to 6, n1.frc to n6.frc.gz
* free covers plus critical sets, N = 1 to 6, n1.frcs to n6.frcs.gz
* pictures of free cover and critical sets, N = 1 to 6, n1.pdf to n6.pdf
  (n6.pdf is a curated subset of all the covers).

## Code

* lcaEnum.c is a reference programme which generates polyominoes and covers
  and outputs the free covers with their symmetry group sizes.
* exact.h/c and util.h/c are the libexact "dancing links" utility software. 


