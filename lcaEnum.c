
/*** lcaEnum.c    25 Jul 26 ... 14 Dec 26 
 
     copyright  2026    Colin Ramsay

     Baseline code to enumerate N-ominoes and N-omino covers of the NxN grid.  
     Starting point for code to generate & investigate polyominoes and covers.
     As it stands, it simply generates & dumps free covers for 'small' N. 
     ("P", for polyomino, is used instead of "N" in the code.)

     gcc -std=c99 -pedantic -Wall -O3 -o lcaEnum lcaEnum.c exact.c util.c

Notes:
- To the best of my knowledge this code is correct, albeit rough'n'ready.
- The free covers are dumped in the order they are found; the list is NOT in
  (lex'c) order.
- Note the distinction bn "pPtr" (a global pointer) which always contains the 
  current fixed Poly, and "ptr" (local pointers) which are specific to a 
  particular function (and may need to be free()'d).

ToDo ...
- The genPosn() code is a bit painful.  If bldData() did some further analysis
  (various edge/corner flags?) it could be made more succinct.
- The dancing-links code in genCov() works just fine.  However it's general
  purpose code (and a bit of the memory junky); a hand-crafted exhaustive search
  would be much faster.
***/

#include <stdlib.h>          /* EXIT_SUCCESS ... */
#include <stdio.h>           /* printf() ... */
#include <time.h>            /* time() ... */

#include "exact.h"           /* for libexact DLX code */

#define  True   1
#define  False  0

#define  UNDEF  -1

/* In principle, since we're using A .. Z as our symbols, we could go up to N=26
enumerating the fixed N-ominoes.  [79,992,676,367,108 fixed 26-ominoes; 64-bit
ints to count.  We could do this with access to a multi-CPU supercomputer.]
Can't get close to this enumerating all the covers; N=7 is doable, but N=8 
(187,497,290,034 fixed covers, need 64-bits) or more would need a hand-crafted 
'intelligent' search and/or some sort of parallelisation. */

#define  Pmin  1
#define  Pmax  26

/* 64-bit UL is ~18.4 x 10^18, which would allow a count of the fixed covers up 
to N=10 ('estimated' count ~385 x 10^15). */

typedef unsigned char      UC;              /* 1 'byte' = 8 bits */
typedef unsigned short     US;              /* 16 bits */
typedef unsigned int       UI;              /* 32 bits */
typedef unsigned long      UL;              /* 64 bits */
typedef unsigned long long ULL;             /* ditto (NOT 128 bits) */

/* An N-cover is a dissection of the NxN grid into N N-ominoes.  For convenience
the order N (aka P) and its square are defined constants; they're used as array 
sizes.  Must have Pmin <= P <= Pmax. */

#define  P   5
#define  PS  (P*P)

/* Various counts/statistics ... 
Types may need adjusting, depending on settings / code changes. */

UL cofp;          /* count of Fixed Poly */
UL codp;          /* count of Dropped (fixed) Poly */
UL cosp;          /* count of Selected (fixed) Poly */

UL copt;          /* count of Possible Tiles; ie, Possible Poly Positions */
UL codt;          /* count of Dropped Tiles; ie, Invalid/Inadmissible Tiles */
UL cost;          /* count of Selected Tiles; ie, added to Tile List */

UL codc;          /* count of Distinct Covers; ie, Fixed */
UL coic;          /* count of Inequivalent Covers; ie, Free */

/* Stuff for Redelmeier's algorithm ...
Note that X can run from -(P-2) to +(P-1) and Y can run from 0 to +(P-1).  With 
a 1 wide guard all round, we need -(P-1) .. +P and -1 .. +P.  So the indexing 
offsets are +(P-1) & +1.  We use -P as an end-of-stack value, since it's never 
used. */

int tile[P][2];              /* current polyomino's x/y coords */
UL t[P+1];                   /* counts of (fixed) polyominoes  */

int freept[2*P][P+2];        /* the free points - boolean */
int succpt[2*P][P+2][2];     /* the successor points - x/y */

#define  Xoff  (P-1)
#define  Yoff  1
#define  Eos   -P

int cntR, cntC;              /* bounding box rows/cols for current Poly */

/* The PxP tiling[][] array will contain the current dissection, aka polyomino 
cover, aka tiling.  It's explicitly set up by genCov() for each cover and then 
processed by process().  The cells of the tiles are labelled arbitrarily 0..P-1.
   However, recurse(), logTile() and genPosn() run (& complete) before genCov() 
is called, so we can reuse (?pre-use) the array for the fixed poly and poly 
placement code.
   Given a fixed poly (size P) and its bounding box (size cntR x cntC), we
partition the contents into: holes; polyomino; connected components (wrt the 
bounding box) of the cells external to the poly.  With this info we can find (& 
drop) holey polys and check whether placing the poly on one or more of the NxN 
grid's boundaries is 'valid' or not.  
  CardE is the count of all external cells, and if P + cardE < RC then the poly 
is holey. The number of components and their sizes are given by ccCnt and 
ccSiz[] respectively.  Is 2P a reasonable bound; too small, too large? 
   In principle, the definition should be "int tiling[P][P];".  However the
compiler spits out an "array subscript X is above array bounds" warning.  It's
analysis cannot detect that a subscript of "X" cannot occur.  See, eg, sanity
check at the start of visit().  So, bit of a kludge, use Pmax instead. */

int tiling[Pmax][Pmax];
int cardE, ccCnt, ccSiz[2*P+1];

/* Counts of |SG| = 1/2/4/8, only [1]/[2]/[4]/[8] are used.  sgCnt[] for all the
covers generated (ie, fixed) and sgCntR[] is for the rep'ves (ie, free).
SG = symmetry group = subgroup of the dihedral group of order 8 = D_4 */

int sgCnt[9], sgCntR[9];

char *uc = "ABCDEFGHIJKLMNOPQRSTUVWXYZ";    /* 0,1,... ->  A,B,... */

/* These two sets of eight arrays are the symbol labelling and labelled
reorderings for scan 0 to 7 resp.  rCnt is the number times the least in lex
order occurs (ie, the size of the symmetry group of the cover). */

int sl[8][P];
int lr[8][PS];
int rCnt;

/* Self-extending array of pointers to Poly ***********************************/

/* Poly struct stores the P cell numbers - subset of {0, ..., P^2-1} - of a tile
(ie, a fixed polyomino at specific position in PxP grid), in order.  The entries
in cells[] are sorted in logTile().  An array of pointers is used.  [Using US,
instead of int, doesn't really help, since it's the DLX code that needs all that
memory (its array can get v. large).  In fact, it causes problems - see the 
JIS/sgFull3.err1 file.] */

typedef struct Poly
  { int cells[P]; }
Poly;

/* Array of tile pointers, starting allocation, current allocation and size. */

Poly **tpArr = NULL;

#define  ALL  512

UL arrAlloc, arrSize;

Poly *pPtr;                       /* reusable Poly, for current fixed Poly */

Poly *newPoly(void)
  {
  Poly *ptr;
  if ((ptr = (Poly*)malloc(sizeof(Poly))) == NULL)
    {
    printf("** Unable to malloc Poly struct in newPoly() **\n");
    exit(EXIT_FAILURE);
    }
  return ptr;
  }

/* Utilities ******************************************************************/

void abend(char *s)
  {
  printf("\n** ABEND: %s **\n\n", s);
  fflush(stdout);
  exit(EXIT_FAILURE);
  }

/* Print Poly struct as a P-omino position (aka, tile).  The cells in the PxP
grid are 'labelled' 0, .., P^2-1 in row-major order, and the P cells in a tile 
are stored in ptr->cells[0, .., P-1]. */

void prtPosnPoly(Poly *ptr)
  {
  int r, c, pc;         /* current row, column and polyomino cell */            

  pc = 0;
  for (r = 0; r < P; r++)
    {
    printf("#  ");
    for (c = 0; c < P; c++)
      {
      if (ptr->cells[pc] == r*P + c) { printf(" X");  pc++; }
      else                           { printf(" ."); }
      }
    printf("\n");
    }
  }
  
/* Simply dump the current contents of tiling[][] array, which are ASSUMED to be
the current Poly & its bounding box (cntR/cntC) after running bldData().  Do not
use this to pretty-print the covers! */

void prtTiling(void)
  {
  int r, c;
  for (r = 0; r < cntR; r++)
    {
    printf("  ");
    for (c = 0; c < cntC; c++)
      { printf(" %2d", tiling[r][c]); }
    printf("\n");
    }
  }

/* Print the curent fixed cover's standard labelling - the current scan 0 (in
lr[0][]), but translating 0,1,... to A,B,...  If this if the rep've free cover,
this will be the canonic standard labelling of this cover. */

void prtStdLab(void)
  {
  int cell;
  for (cell = 0; cell < PS; cell++) 
     { 
     if (cell % P == 0) { printf(" "); }
     printf("%c", uc[ lr[0][cell] ]); 
     }
  }

/* Compare labelled reorderings, returning -1, 0, +1 as the first scan is less
then, equal to, greater than the second. */

int cmpLR(int s1, int s2)
  {
  int i;

  for (i = 0 ; i < PS; i++)
    {
    if (lr[s1][i] < lr[s2][i]) { return -1; }
    if (lr[s1][i] > lr[s2][i]) { return +1; }
    }

  return 0;
  }

/* process() : ****************************************************************/

/* Process the fixed cover in tiling[][] from genCover().  Scan through this in 
all x8 orientations, with scan #0 being the cover as given.  This gives the x8
standard labellings.  We track and count the least of these, giving the value of
|SG|.  If this is scan #0, it's the class representative (ie, the free cover), 
so it's logged and printed.  We also log all the |SG| values.  When the
enumeration is complete we use Burnside's Lemmma to calculate the implied fixed
values from the free values.  Since the list of generated fixed covers is 
guaranteed to include all of each equiv class all the class rep'ves are 
guaranteed to be somewhere in the list. */

void process(void)
  {
  int row, col, dat, ind, sCnt;
  int currM, i;                        /* current minimum, loop index */

  /* Scan 0 ... */

  sCnt = 0;                            /* zero next symbol label */
  ind = 0;                             /* zero current index into lr[][] */
  for (row = 0; row < P; row++)
    {
    for (col = 0; col < P; col++)
      {
      dat = tiling[row][col];
      if (sl[0][dat] == UNDEF)
        { sl[0][dat] = sCnt++; }
      lr[0][ind++] = sl[0][dat];
      }
    }

  /* Scan 1 ... */

  sCnt = ind = 0;
  for (col = P-1; col >= 0; col--)
    {
    for (row = 0; row < P; row++)
      {
      dat = tiling[row][col];
      if (sl[1][dat] == UNDEF)
        { sl[1][dat] = sCnt++; }
      lr[1][ind++] = sl[1][dat];
      }
    }

  /* Scan 2 ... */

  sCnt = ind = 0;
  for (row = P-1; row >= 0; row--)
    {
    for (col = P-1; col >= 0; col--)
      {
      dat = tiling[row][col];
      if (sl[2][dat] == UNDEF)
        { sl[2][dat] = sCnt++; }
      lr[2][ind++] = sl[2][dat];
      }
    }

  /* Scan 3 ... */

  sCnt = ind = 0;
  for (col = 0; col < P; col++)
    {
    for (row = P-1; row >= 0; row--)
      {
      dat = tiling[row][col];
      if (sl[3][dat] == UNDEF)
        { sl[3][dat] = sCnt++; }
      lr[3][ind++] = sl[3][dat];
      }
    }

  /* Scan 4 ... */

  sCnt = ind = 0;
  for (col = 0; col < P; col++)
    {
    for (row = 0; row < P; row++)
      {
      dat = tiling[row][col];
      if (sl[4][dat] == UNDEF)
        { sl[4][dat] = sCnt++; }
      lr[4][ind++] = sl[4][dat];
      }
    }

  /* Scan 5 ... */

  sCnt = ind = 0;
  for (row = 0; row < P; row++)
    {
    for (col = P-1; col >= 0; col--)
      {
      dat = tiling[row][col];
      if (sl[5][dat] == UNDEF)
        { sl[5][dat] = sCnt++; }
      lr[5][ind++] = sl[5][dat];
      }
    }

  /* Scan 6 ... */

  sCnt = ind = 0;
  for (col = P-1; col >= 0; col--)
    {
    for (row = P-1; row >= 0; row--)
      {
      dat = tiling[row][col];
      if (sl[6][dat] == UNDEF)
        { sl[6][dat] = sCnt++; }
      lr[6][ind++] = sl[6][dat];
      }
    }

  /* Scan 7 ... */

  sCnt = ind = 0;
  for (row = P-1; row >= 0; row--)
    {
    for (col = 0; col < P; col++)
      {
      dat = tiling[row][col];
      if (sl[7][dat] == UNDEF)
        { sl[7][dat] = sCnt++; }
      lr[7][ind++] = sl[7][dat];
      }
    }

  currM = 0;                           /* which scan is the least ... */
  for (i = 1; i < 8; i++)
    { if (cmpLR(i,currM) < 0) { currM = i; } }

  rCnt = 0;                            /* ... how often does it occur */
  for (i = 0; i < 8; i++)
    { if (cmpLR(i,currM) == 0) { rCnt++; } }

  /* Here, scan #currM (which may or may not be the current scan) is less than 
  or equals all other scans.  So it's the canonic form, and the current cover's
  symmetry group has size rCnt.  If currM is the *current* *fixed* cover (ie, 
  scan 0), we have the free cover and its canonic labelling. */

  if (8 % rCnt != 0) { abend("process(): rCnt does NOT divide 8"); }

  sgCnt[rCnt]++;
  if (currM == 0) 
    { 
    coic++;
    sgCntR[rCnt]++; 
    printf("%d", rCnt);
    prtStdLab();
    printf(" \n");
    fflush(stdout);
    }

  return;
  }

/* genCov() : *****************************************************************/

/* Takes the array of (all/valid) polyomino positions, builds the exact cover 
DLX problem, then generates all distinct covers.  Our exact cover array has P^2 
rows, one for each cell; ie, positions 0..P^2-1, in term of rows & cols 0..P-1. 
There are cost cols, one for each of the Poly positions in the array, numbered 
0..cost-1.  Each Poly col has P entries. */

void genCov(void)
  {
  int r,c, i,j, pCol;
  Poly *ptr;
  exact_t *e = exact_alloc();
  int stk, l;  
  const int *b;

  for (r = 0; r < P; r++)
    { for (c = 0; c < P; c++) { exact_declare_row(e, r*P + c, 1); } }

  for (pCol = 0; pCol < arrSize; pCol++)
    {
    ptr = tpArr[pCol];
    exact_declare_col(e, pCol, 1);
    for (i = 0; i < P; i++)
      { exact_declare_entry(e, ptr->cells[i], pCol); }
    }
  
  /* stk is the size of the soln (ie, xP tiles), with the b(i) being the indices
  into tpArr[] for the struct Poly pointers. */

  while ((b = exact_solve(e, &stk)) != NULL) 
    { 
    codc++;

    /* Sanity check: delete after testing? */
    if (stk != P)
      { abend("genCov(), soln size stk not equal to P"); }

    for (i = 0; i < stk; i++)
      {
      ptr = tpArr[ b[i] ];
      for (j = 0; j < P; j++)
        { l = ptr->cells[j];  tiling[l/P][l%P] = i; }
      }

    /* UNCOMMENT to dump ALL the fixed covers as they're found. */
    /**
    printf("fc #%lu \n", codc);
    for (r = 0; r < P; r++)
      {
      printf("  ");
      for (c = 0; c < P; c++)
        { printf(" %2d", tiling[r][c]); }
      printf("\n");
      }
    **/

    /* Zero symbol labelling arrary for symmetry group calcul'n. */
    for (i = 0; i < 8; i++)
      { for (j = 0; j < P; j++) { sl[i][j] = UNDEF; } }

    process();
    }

  exact_free(e);
  }

/* genPosn() : ****************************************************************/

/* The add2Lst() function is a utility to append (a pointer to a copy of) the 
current tile (aka, a positioned polyomino) to the tile pointer array tpArr[].  
pTmp must not be free()'d. */

void add2Lst(int r, int c, char *s)
  {
  int i;
  Poly *pTmp = newPoly();

  for (i = 0; i < P; i++)
    { pTmp->cells[i] = pPtr->cells[i] + r*P + c; }

  cost++;

  /* UNCOMMENT to see the selected tiles as they are added to tpArr[]. */
  /**
  printf("# Poly/Posn %lu/%lu, (%d,%d), %s\n", t[P], cost, r, c, s);
  prtPosnPoly(pTmp);
  **/

  if (arrAlloc == arrSize)
    {
    arrAlloc = 2*arrAlloc;
    if ((tpArr = (Poly**)realloc(tpArr, arrAlloc*sizeof(Poly*))) == NULL)
      { abend("add2Lst(), unable to realloc() tpArr[]"); }
    }

  tpArr[arrSize] = pTmp;
  arrSize++;
  }

/* Function genPosn() takes the current fixed polyomino, generates and tests 
all positions, and add the valid ones to the list.  For each fixed Poly the top 
row & left col are index 0 (by construction), we need bottomrow & rightcolumn 
(br, rc) indices.  Now easy to generate and check all possible placements.
   At entry, the cntR by cntC portion of the bounding box contains 1
for the cardF = P cells of the current fixed P-omino and 2+ for the cardE cells 
on the P-ominoes exterior.  The P-onimo is guaranteed hole-free (UNDEF -> hole).
   The code here is ... overcomplicated, and needs a rework.
*/

void genPosn(void)
  {
  int br, rc;                          /* bottom row/right col, max indices */
  int r, c;                            /* row/col loop variables */
  int okN, okS, okE, okW;              /* edge flags */
  int min1, max1;                      /* 1st/last indices of 1 in row/col */
  int comp;                            /* comp 'tag' at [min1] */

  /* Process all possible positions for the bounding rectangle, incl the 
  Fixed Poly' position; the "-1" converts row/col sizes to max indices.  Work 
  thro' all possibilites and figure out all valid positionings.  The Poly is 
  hole-free, so P + cardE == cntR * cntC. */

  br = cntR - 1;        /* row indices, 0 .. br */
  rc = cntC - 1;        /* col indices, 0 .. rc */

  copt += (P-br)*(P-rc);

  /* UnCOMMENT to print out the current 'selected fixed poly', with it's 
  bounding box, possible positions and tagged cells. */
  /**
  int i;
  printf("** Fix Poly %lu, %dx%d (%d), cardE=%d, ccCnt=%d", t[P], 
                             cntR, cntC, (P-br)*(P-rc), cardE, ccCnt);
  printf(", ccSiz=[");
  for (i = 0; i < ccCnt; i++) 
    { printf("%s%d", i == 0 ? "" : ",", ccSiz[i+2]); }
  printf("] \n");
  prtTiling();
  **/

  /* Poly is a rectangle, generate & add all positions, then return ... */

  if (cardE == 0)
    {
    for (r = 0; r + br < P; r++)
      {
      for (c = 0; c + rc < P; c++)
        { add2Lst(r,c, "rect"); }
      }
    return;
    }

  /* Generate & add all 'non-edge' positions, then drop thro' ... */

  for (r = 1; r + br < P-1; r++)
    {
    for (c = 1; c + rc < P-1; c++)
      { add2Lst(r,c, "non-edge"); }
    }

  /* The okX flags are set F if the Poly CANNOT be placed on edge X.  For the
  corners, they must pass two edge tests (okX & okY) + a corner test. */

  okN  = okS  = okE  = okW  = True;

  /* All 4 edges must have at least one cell set to 1.  If an edge has at least 
  3 rows/cols, then a NON-corner component is possible.  The indices run from 0 
  to br/rc; so x3 rows/cols -> 0,1,2. */

  /* NB: for N>=5 it is possible for a non-corner tile to have a central hole 
  in, say, the North row.  This means that 1 or more North-edge tiles is dropped
  but these are not recorded.  The exact number of dropped tiles for an edge is 
  P-1 - cntR/c; this excludes the 4 corner tiles. */

  /* Top / North edge ... */

  if (rc > 1)                     /* N edge, row 0 */
    {
    for (min1 = 0; min1 <= rc; min1++)
      { if (tiling[0][min1] == 1) { break; } }
    for (max1 = rc; max1 >= 0; max1--)
      { if (tiling[0][max1] == 1) { break; } }

    while (max1 > min1 + 1)       /* component(s) possible */
      {
      min1++;
      comp = tiling[0][min1];

      if (comp != 1)              /* not part of the P-omino */
        {
        if (ccSiz[comp] % P != 0)
          {
          okN = False;                 /* can't place on N edge */
          break;                       /* exit while() */
          }

        do { min1++; } while (tiling[0][min1] != 1);       /* ?any more */
        }
      }
    }

  if (okN)                        /* N edge, ex NW & NE corners */
    { 
    for (c = 1; c + rc < P-1; c++)
      { add2Lst(0,c, "N-edge"); }
    }
  else
    { for (c = 1; c + rc < P-1; c++) { codt++; } }

  /* Bottom / South edge ... */

  if (rc > 1)                     /* S edge, row br */
    {
    for (min1 = 0; min1 <= rc; min1++)
      { if (tiling[br][min1] == 1) { break; } }
    for (max1 = rc; max1 >= 0; max1--)
      { if (tiling[br][max1] == 1) { break; } }

    while (max1 > min1 + 1)       /* component(s) possible */
      {
      min1++;
      comp = tiling[br][min1];
      if (comp != 1)              /* not part of the P-omino */
        {
        if (ccSiz[comp] % P != 0)
          {
          okS = False;
          break;                  /* exit while(), can't place on S edge */
          }

        do { min1++; } while (tiling[br][min1] != 1);
        }
      }
    }

  if (okS)                        /* S edge, ex SW & SE corners */
    { 
    for (c = 1; c + rc < P-1; c++)
      { add2Lst(P-1-br,c, "S-edge"); }
    }
  else
    { for (c = 1; c + rc < P-1; c++) { codt++; } }

  /* Left / West edge ... */

  if (br > 1)                     /* W edge, col 0 */
    {
    for (min1 = 0; min1 <= br; min1++)
      { if (tiling[min1][0] == 1) { break; } }
    for (max1 = br; max1 >= 0; max1--)
      { if (tiling[max1][0] == 1) { break; } }

    while (max1 > min1 + 1)       /* component(s) possible */
      {
      min1++;
      comp = tiling[min1][0];

      if (comp != 1)              /* not part of the P-omino */
        {
        if (ccSiz[comp] % P != 0)
          {
          okW = False;
          break;                  /* exit while(), can't place on N edge */
          }

        do { min1++; } while (tiling[min1][0] != 1);
        }
      }
    }

  if (okW) 
    { 
    for (r = 1; r + br < P-1; r++)
      { add2Lst(r,0, "W-edge"); }
    }
  else
    { for (r = 1; r + br < P-1; r++) { codt++; } }

  /* Right / East edge ... */

  if (br > 1)                     /* E edge, col rc */
    {
    for (min1 = 0; min1 <= br; min1++)
      { if (tiling[min1][rc] == 1) { break; } }
    for (max1 = br; max1 >= 0; max1--)
      { if (tiling[max1][rc] == 1) { break; } }

    while (max1 > min1 + 1)       /* component(s) possible */
      {
      min1++;
      comp = tiling[min1][rc];

      if (comp != 1)              /* not part of the P-omino */
        {
        if (ccSiz[comp] % P != 0)
          {
          okE = False;
          break;                  /* exit while(), can't place on N edge */
          }

        do { min1++; } while (tiling[min1][rc] != 1);
        }
      }
    }

  if (okE) 
    {
    for (r = 1; r + br < P-1; r++)
      { add2Lst(r,P-1-rc, "E-edge"); }
    }
  else
    { for (r = 1; r + br < P-1; r++) { codt++; } }

  /* The TopLeft/NW, BottomLeft/SW, TopRight/NE & BottomRight/SE corners ... 
  Note that the only tiles which can touch >1 corners are the 1xN & Nx1, and
  these are processed first off, as rectangles. */

  if (okN && okW) 
    { 
    comp = tiling[0][0];
    if ((comp == 1) || (ccSiz[comp] % P == 0))
      { add2Lst(0,0, "NW-corner"); }
    else { codt++; }
    }
  else { codt++; }

  if (okS && okW) 
    {
    comp = tiling[br][0];
    if ((comp == 1) || (ccSiz[comp] % P == 0))
      { add2Lst(P-1-br,0, "SW-corner"); }
    else { codt++; }
    }
  else { codt++; }

  if (okN && okE) 
    {
    comp = tiling[0][rc];
    if ((comp == 1) || (ccSiz[comp] % P == 0))
      { add2Lst(0,P-1-rc, "NE-corner"); }
    else { codt++; }
    }
  else { codt++; }

  if (okS && okE) 
    {
    comp = tiling[br][rc];
    if ((comp == 1) || (ccSiz[comp] % P == 0))
      { add2Lst(P-1-br,P-1-rc, "SE-corner"); }
    else { codt++; }
    }
  else { codt++; }

  /* All possible poly placements have been tested, classified and added or
  dropped.  Return -> logTile() -> recurse(). */
  }

/* logTile() : ****************************************************************/

/* The visit() & bldData() functions are utility routines for logTile() that 
build the tiling[][], cardE, ccCnt and ccSiz[] data set. */

void visit(int r, int c)
  {
  /* Sanity check - remove after testing? */
  if (ccCnt >= 2*P)
    { abend("visit(), ccSiz[] overflow"); }
  if (r < 0 || r > cntR - 1 || c < 0 || c > cntC - 1)
    { abend("visit(), r/c out of bounds"); }

  tiling[r][c] = ccCnt+1;   
  ccSiz[ccCnt+1]++;
  cardE++;

  /* West ... */
  if (c > 0        && tiling[r][c-1] == UNDEF) { visit(r,c-1); }

  /* North ... */
  if (r > 0        && tiling[r-1][c] == UNDEF) { visit(r-1,c); }

  /* East ... */
  if (c < cntC - 1 && tiling[r][c+1] == UNDEF) { visit(r,c+1); }

  /* South ... */
  if (r < cntR - 1 && tiling[r+1][c] == UNDEF) { visit(r+1,c); }
  }

/* TBA: Augment data set with flags for N/S/E/W edges and NW/NE/SW/SE corners, 
to help simplify genPos(). */

void bldData(void)
  {
  int r, c, i, tmp;

  /* Init all cells with UNDEF (-1), and then Poly cells with 1. */

  for (r = 0; r < cntR; r++)
    { for (c = 0; c < cntC; c++) { tiling[r][c] = UNDEF; } }

  tmp = 0;
  for (i = 0; i < P; i++)
    {
    r = pPtr->cells[i] / P;
    c = pPtr->cells[i] % P;
    tiling[r][c] = 1;
    tmp++;        
    }

  if (tmp != P)              /* Sanity check - remove after testing? */
    { abend("logTile(), tmp does not equal P"); }

  cardE = ccCnt = 0;
  for (i = 0; i < 2*P; i++) { ccSiz[i] = 0; }

  /* Nothing to do, incls single row / col tiles (necessarily hole-free) ... */

  if (cntR * cntC == P)  { return; }

  if (cntR == 1 || cntC == 1)     /* Sanity check - remove after testing? */
    { abend("logTile(), single row or column"); }

  /* BndBox cannot have a single row or a single col. Go round the BndBox CW 
  from top-left: (0,0) -- (0,cntC-1) ; (1,cntC-1) -- (cntR-1, cntC-1) ; 
  (cntR-1, cntC-2) -- (cntR-1, 0) ; (cntR-2,0) -- (1,0).  If cell is tagged 
  UNDEF, visit it and tag components 1st, 2nd, 3rd, ... using 2, 3, 4, ... */

  for (c = 0; c <= cntC - 1; c++)
    { if (tiling[0][c] == UNDEF) 
        { ccCnt++;  visit(0, c); } }

  for (r = 1; r <= cntR - 1; r++)
    { if (tiling[r][cntC - 1] == UNDEF) 
      { ccCnt++;  visit(r, cntC - 1); } }

  for (c = cntC - 2; c >= 0; c--)
    { if (tiling[cntR - 1][c] == UNDEF) 
        { ccCnt++;  visit(cntR - 1, c); } }

  for (r = cntR - 1; r >= 1; r--)
    { if (tiling[r][0] == UNDEF) 
      { ccCnt++;  visit(r, 0); } }
  }

/* Function logTile() processes the new fixed Poly of size tsiz (= P), with its
cells' (X,Y) coordinates in tile[0, .., P-1][0, 1].  The tile's is (0,0) and X 
incr to the right and Y upwards.  For fixed polyominoes in the PxP square the 
ref'ce position is as far up and to the left as possible.  So the bounding box
coords are (R,C) with the origin (0,0) at the top left and C incr to the right 
and R downwards.  So X becomes C and Y becomes R.  The least X has to become 
C=0: ie, C = X - min(set of X).  We have to invert the order for Y, with the 
maximum Y becoming R = 0. 
   With the polyomino in our standard position we convert the xP R/C coord pairs
to cell numbers (in 0..P^2-1) and build a Poly struct.  bldData() uses this to 
build the list of valid Poly positions in the PxP grid (ie, the tiles).
   If a tile's positions are added to the list in genPosn(), the tiles' data
is copied to new Poly(s).  So we do not need a free() call for pPtr global, 
since its data is updated on every call. */

void logTile(int tsiz)
  {
  int i, j, x, y, r, c, tmp;
  int minX = P, maxY = -1;
  int cMax = 0, rMax = 0;

  for (i = 0; i < tsiz; i++)           /* min/max X/Y indices */
    {
    x = tile[i][0];
    y = tile[i][1];

    if (x < minX) { minX = x; }
    if (y > maxY) { maxY = y; }
    }

  for (i = 0; i < tsiz; i++)           /* bounding box row/col (max) indices */
    {
    x = tile[i][0];
    y = tile[i][1];

    c = x - minX;
    r = maxY - y;

    if (c > cMax) { cMax = c; }
    if (r > rMax) { rMax = r; }

    pPtr->cells[i] = r*P + c;
    }

  /* Record 1+rMax & 1+cMax (ie, row & col counts), and sort array of cells. */

  cntR = rMax + 1;
  cntC = cMax + 1;

  for (i = 0; i < P-1; i++)
    {
    for (j = i+1; j < P; j++)
      {
      if (pPtr->cells[i] > pPtr->cells[j])
        { tmp            = pPtr->cells[i];  
          pPtr->cells[i] = pPtr->cells[j];  
          pPtr->cells[j] = tmp; }
      }
    }

  /* The Poly struct has been set up.  Analyse and build the data set, utilising
  the tiling[][] array. */

  bldData();

  if (P + cardE != cntR * cntC)        /* poly must have hole(s) */
    {
    codp++;

    /* UNCOMMENT to print out the holey fixed polys (P >= 7).  
       Do NOT comment out the return! */
    /**
    printf("** Fix Poly %lu, %dx%d, cardE=%d, ccCnt=%d", 
                                                t[P], cntR, cntC, cardE, ccCnt);
    printf(", ccSiz=[");
    for (i = 0; i < ccCnt; i++) 
      { printf("%s%d", i == 0 ? "" : ",", ccSiz[i+2]); }
    printf("] : dropped (holey)\n");
    prtTiling();
    **/

    return;
    }

  /* UNCOMMENT to print out the non-holey fixed Poly.  Note the running sanity
  check on the possible/dropped/selected tile counts. */
  /**
  printf("**  copt - codp - cost = %lu  **\n", copt - codt -cost);
  printf("** Fix Poly %lu, %dx%d, cardE=%d, ccCnt=%d", 
                                      t[P], cntR, cntC, cardE, ccCnt);
  printf(", ccSiz=[");
  for (i = 0; i < ccCnt; i++) 
     { printf("%s%d", i == 0 ? "" : ",", ccSiz[i+2]); }
  printf("] : hole free\n");
  prtTiling();
  **/

  cosp++;

  /* COMMENT out to skip tile generation (ie, Poly placements).  genCover() will
  run, but generates zilch. */
  
  genPosn();
  
  /* Current fixed poly fully processed, return -> recurse(). */
  }

/* recurse() : ****************************************************************/

/* This is Redelmeier's Algorithm, with the comments matching his outline on
page 196.  The argument tsiz is the size of the current tile at entry, and is 
thus the index for the point(s) to be added.  The arguments x/y are the point 
at the head of the untried stack. */

void recurse(int tsiz, int x, int y)
  {
  int ix,iy,tx,ty,cx,cy;
  int tl,tr,tu,td;

  /* Repeat until the untried set is exhausted ... */

  ix = x;
  iy = y;
  while (ix != Eos && iy != Eos)
    {
    /* 1. Remove an (arbitrary) element from the untried set ... */

    cx = succpt[ix+Xoff][iy+Yoff][0];
    cy = succpt[ix+Xoff][iy+Yoff][1];

    /* 2. Place a cell at this point ... */

    tile[tsiz][0] = ix;
    tile[tsiz][1] = iy;

    /* 3. Count this new polynomio, process if size P ... */

    t[tsiz+1]++;

    if (tsiz == P - 1)
      { logTile(tsiz+1); }

    /* 4. If the size is less than P ... */

    if (tsiz < P-1)
      {
      /* (a) Add *new* neighbours to the untried set ... */

      if (freept[ix+Xoff][iy+Yoff + 1])
        {
        succpt[ix+Xoff][iy+Yoff + 1][0] = cx;
        succpt[ix+Xoff][iy+Yoff + 1][1] = cy;
        cx = ix;
        cy = iy + 1;

        freept[cx+Xoff][cy+Yoff] = False;
        tu = True;
        }
      else
        { tu = False; }
      if (freept[ix+Xoff + 1][iy+Yoff])
        {
        succpt[ix+Xoff + 1][iy+Yoff][0] = cx;
        succpt[ix+Xoff + 1][iy+Yoff][1] = cy;
        cx = ix + 1;
        cy = iy;

        freept[cx+Xoff][cy+Yoff] = False;
        tr = True;
        }
      else
        { tr = False; }
      if (freept[ix+Xoff - 1][iy+Yoff])
        {
        succpt[ix+Xoff - 1][iy+Yoff][0] = cx;
        succpt[ix+Xoff - 1][iy+Yoff][1] = cy;
        cx = ix - 1;
        cy = iy;

        freept[cx+Xoff][cy+Yoff] = False;
        tl = True;
        }
      else
        { tl = False; }
      if (freept[ix+Xoff][iy+Yoff - 1])
        {
        succpt[ix+Xoff][iy+Yoff - 1][0] = cx;
        succpt[ix+Xoff][iy+Yoff - 1][1] = cy;
        cx = ix;
        cy = iy - 1;

        freept[cx+Xoff][cy+Yoff] = False;
        td = True;
        }
      else
        { td = False; }

      /* (b) Call this algorithm recursively ... */

      recurse(tsiz+1, cx,cy);

      /* (c) Remove the new neighbours from the untried set ... */

      if (td)
        { 
        freept[cx+Xoff][cy+Yoff] = True;

        tx = succpt[cx+Xoff][cy+Yoff][0];
        ty = succpt[cx+Xoff][cy+Yoff][1];
        cx = tx;
        cy = ty;
        }
      if (tl)
        {
        freept[cx+Xoff][cy+Yoff] = True;

        tx = succpt[cx+Xoff][cy+Yoff][0];
        ty = succpt[cx+Xoff][cy+Yoff][1];
        cx = tx;
        cy = ty;
        }
      if (tr)
        {
        freept[cx+Xoff][cy+Yoff] = True;

        tx = succpt[cx+Xoff][cy+Yoff][0];
        ty = succpt[cx+Xoff][cy+Yoff][1];
        cx = tx;
        cy = ty;
        }
      if (tu)
        {
        freept[cx+Xoff][cy+Yoff] = True;

        tx = succpt[cx+Xoff][cy+Yoff][0];
        ty = succpt[cx+Xoff][cy+Yoff][1];
        cx = tx;
        cy = ty;
        }
      }

    /* 5. Remove newest cell ... */

    tx = succpt[ix+Xoff][iy+Yoff][0];
    ty = succpt[ix+Xoff][iy+Yoff][1];
    ix = tx;
    iy = ty;
    }
  }

/* main() *********************************************************************/

int main(int argc, char **argv)
  {
  int i, x,y;
  time_t tim;
  clock_t t1, t2;

  if (Pmin < 1 || Pmax < Pmin || Pmax > 26)           /* using A .. Z */
    { abend("main(), must have 1 <= Pmin <= Pmax <= 26"); }

  if (P < Pmin || P > Pmax)
    { abend("main(), tile size must be in Pmin .. Pmax"); }

  tim = time(NULL);
  printf("\n# %s : %s", argv[0], ctime(&tim));        /* incl's trailing '\n' */

  printf("\n# sizeof(): UC = %d, US = %d, UI = %d, UL = %d, ULL = %d\n", 
                              (int)sizeof(UC), (int)sizeof(US), (int)sizeof(UI),
                                             (int)sizeof(UL), (int)sizeof(ULL));
  printf("# P = %d, sizeof(struct Poly) = %d\n", P, (int)sizeof(struct Poly));

  printf("\n");
  printf("## Generating & positioning the fixed %d-ominoes ...\n", P);
  printf("\n");
  fflush(stdout);

  t1 = clock();

  /* Set-up for: recurse() -> logTile() -> genPosn() */

  for (i = 1; i <= P; i++) { t[i] = 0; }

  for (x = -P+1; x <= P; x++)
    {
    for (y = -1; y <= P; y++)
      {
      if (y >= 0 && x >= 0 && x <= P-1-y)
        { freept[x+Xoff][y+Yoff] = True; }
      else if (y >= 1 && x < 0 && x >= -P+1+y)
        { freept[x+Xoff][y+Yoff] = True; }
      else
        { freept[x+Xoff][y+Yoff] = False; }

      succpt[x+Xoff][y+Yoff][0] = Eos;
      succpt[x+Xoff][y+Yoff][1] = Eos;
      }
    }

  pPtr = newPoly();               /* reusable Poly struct for logTile() etc */

  cofp = codp = cosp = 0;
  copt = codt = cost = 0;

  if ((tpArr = (Poly**)malloc(ALL*sizeof(Poly*))) == NULL)
    { abend("main(), unable to initialise tpArr[]"); }
  arrAlloc = ALL;
  arrSize = 0;

  /* The initial untried stack (head) is (0,0), which is not free ... */
  freept[0+Xoff][0+Yoff] = False;

  recurse(0,0,0);

  printf("# Tile counts = [");
  for (i = 1; i <= P; i++)
    { printf(" %lu", t[i]); }
  printf(" ]\n");

  cofp = t[P];
  printf("# Count of fixed polyominoes = %lu\n", cofp);
  printf("# Count of dropped polyominoes = %lu\n", codp);
  printf("# Count of selected polyominoes = %lu\n", cosp);

  printf("# Count of possible tiles = %lu\n", copt);
  printf("# Count of dropped tiles = %lu\n", codt);
  printf("# Count of selected tiles = %lu\n", cost);
  printf("# - arrAlloc = %lu, arrSize = %lu\n", arrAlloc, arrSize);

  /* Consistency checks ... */

  if (cofp != codp + cosp)
    { abend("main(), cofp != codp + cosp"); }

  if (copt != codt + cost)
    { abend("main(), copt != codt + cost"); }

  /** Old tracing code ...
  if (copt != codt + cost)
    { 
    if (copt > codt + cost)
      { printf("# Warning: copt - codt - cost = +%lu\n", copt - (codt+cost)); }
    else if (copt < codt + cost)
      { printf("# Warning: copt - codt - cost = -%lu\n", (codt+cost) - copt); }
    }
  **/

  t2 = clock();
  printf("\n");
  printf("## ... CPU time = %0.3fs\n", (double)(t2-t1)/(double)CLOCKS_PER_SEC);
  printf("\n");
  fflush(stdout);

  /* UNCOMMENT to exit after generating & processing the polyominoes and the
  tiles, skipping the cover generation step. */
  /**
  printf("  **  Generation & positioning completed  ** \n\n");
  exit(EXIT_SUCCESS);
  **/

  printf("## Generating fixed covers & dumping free covers ...\n"); 
  printf("\n");
  fflush(stdout);

  t1 = clock();

  /* Set-up for: genCov() -> process() */

  codc = coic = 0;
  for (i = 0; i < 9; i++) { sgCnt[i] = sgCntR[i] = 0; }

  genCov();

  printf("\n");
  printf("# Count of fixed covers = %lu\n", codc);
  printf("# Count of free covers = %lu\n", coic);

  printf("#   symmetry :      1       2       4       8\n");
  printf("#      fixed : %6d  %6d  %6d  %6d\n",
                                        sgCnt[1], sgCnt[2], sgCnt[4], sgCnt[8]);
  printf("#      free  : %6d  %6d  %6d  %6d\n",
                                    sgCntR[1], sgCntR[2], sgCntR[4], sgCntR[8]);

  t2 = clock();
  printf("\n");
  printf("## ... CPU time = %0.3fs\n", (double)(t2-t1)/(double)CLOCKS_PER_SEC);
  printf("\n");
  fflush(stdout);

  /* Consistency checks ... */

  if (codc != sgCnt[1] + sgCnt[2] + sgCnt[4] + sgCnt[8])
    { abend("main(), codc != sum(sgCnt[i]"); }

  if (coic != sgCntR[1] + sgCntR[2] + sgCntR[4] + sgCntR[8])
    { abend("main(), coic != sum(sgCntR[i]"); }

  if (codc != 8*sgCntR[1] + 4*sgCntR[2] + 2*sgCntR[4] + sgCntR[8])
    { abend("main(), Burnside's Lemma not satisfied"); }

  tim = time(NULL);
  printf("# %s : %s\n", argv[0], ctime(&tim));        /* note 'extra' '\n' */

  return EXIT_SUCCESS;
  }


