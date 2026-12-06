NFS_factory: An implementation of Coppersmith's factorization factory.
Erik Branger


Introduction
------------

NFS_factory is my attempt at implementing Coppersmith's factorization factory method, in a hopefully efficient manner. The program takes pre-computed and stored Number Field Sieve (NFS) relations, that are valid for the shared polynomial to be used by all factorizations, performs a batch smoothness test, identifies the relations and obtains the full factorization of the relations, and outputs them. It is designed to take NFS relations in a GGNFS/msieve format, and to output the results in the same format. msieve, or alternatively CADO-NFS, can then perform the post-processing, i.e. the linear algebra and square root, to finish the factorization. The program also requires a polynomial file specifying the polynomial pair of the factorization and reads those in a GGNFS format.

My original inspiration to write this program was the SNFS factorization of 17 Mersenne numbers using the method, demonstrating that performance gains were possible using a batch factorization approach. I have so far used the program to factor about 800 SNFS numbers of difficulty 220 digits sharing a rational polynomial, and about 300 of difficulty 240. These factorizations also show that the factoring effort per number using Coppersmith's approach can be reduced by more than 50%, provided that the initial sieving cost can be amortized over sufficiently many numbers.

Developing this started as more of a programming exercise and an excuse to learn more about the Number Field Sieve and Coppersmith’s factorization factory idea, rather than an attempt to make the fastest or cleanest version possible. Later, using Claude, the program was both optimized and also ported to GPU, so by now it should also have good performance.

Using NFS_factory
-----------------

NFS_factory exists in a GPU and a CPU version. The GPU version runs on an NVIDIA GPU, and is on my system about 10 times faster than using 16 CPU cores with the CPU version. Build instructions are provided for Windows (Visual Studio) and Linux (makefile).

The first step in using Coppersmith's factorization factory is to sieve for relations for the common side and store them. The state of the art is to use Markus Tervooren's gpusieve (https://github.com/mtvb/gpusieve). I have previously used the Franke-Kleinjung lattice siever gnfs-lasieve, and the lattice siever in CADO-NFS can also be used. They need a polynomial file with the correct values for the polynomial you want to sieve, and a trivial dummy polynomial on the other side, that factors with little effort. A dummy polynomial such as x-1 or similar can work, and will require minimal time to sieve and factor. The number to factor may need to be set for the sievers to run, which is determined from the dummy polynomial.

Once enough relations have been stored, it is time for NFS_factory to start working. The program is invoked from the command line taking three arguments and some additional options:

NFS_factory <polynomial file name> <saved relation file name> <output file name> [-rels N] [-threads N] [-gpu N] [-verbose]
or
NFS_factory <polynomial file name> -list <list file name> <output file name> [-rels N] [-threads N] [-gpu N] [-verbose]

The polynomial file describes the polynomial used for the current factorization, in GGNFS format with a few extra options, detailed below. The relation file contains the NFS relations stored by the sieving procedure, in the GGNFS/msieve relation format, or one of two binary formats that save space (see "Relation file formats" below). If a list is used, the list is a file with one filename per line, which will run in sequence. The output file name is where the found relations are stored.

-rels N stops the program after N relations are found. It will finish the batches already started and the 3LP candidates found so far, so you may get some extra. A resume file is written to continue the program if more relations are needed, which can resume from the middle of a file.

-threads N sets the number of threads for the checks done on the CPU: the cofactors of the relation values and the factoring of the relations found (default 1 in the CPU build). The number of remainder trees run in parallel is set by trees and pipeline in the polynomial file (see below). The GPU build does most of this work on the GPU and only needs a few threads for what is left; one thread is usually enough (its default is 8, or the number of hardware threads if that is less).

-gpu N selects which GPU is used for the GPU build, numbered from 0 (default 0); the one used is printed at the start. If the GPU build has no code for the compute capability of the GPU (see "Compiling the code.txt" for building for other GPUs), it stops with a message saying so; on a computer without a suitable GPU, use the CPU build.

A relation file named - in the input to NFS_factory (as the relation file, or as one line of a list) is an .ab file read from standard input, so that a compressed relation set can be checked without unpacking it first:

xz -dc -T4 store.ab.xz | NFS_factory_gpu <polynomial file name> - <output file name>

On Linux, a relation file that is not a regular file (a named pipe) is read the same way. Such a stream is read once, from its start: when an interrupted run is resumed, the relations it had done are skipped by reading past them, so it must be given the same input again (a shorter one is an error). A list can name - only once.

If you have relations split into multiple files, the driver script batchmsieve.py can be used to process the files in order, and use msieve to finish the factorization. 


Relation file formats
---------------------

The format of a relation file is chosen from its name:
- .bin: a custom binary format that can save some space. A relation is stored as: (int)a, (uint)b, (uint)number of primes in the relation, (uint)each prime in the relation, all 32-bit. The primes are those of the side that is not batch checked, which are printed for the relations found. This format needs about 50 bytes per relation for SNFS-240, 84 % of it the primes.
- .ab: only a and b. A header of 16 bytes ("NFAB", then (uint)version 1, (uint)the side whose primes the relations were saved for, and (uint)flags, bit 0 set if the relations were validated), followed by (int64)a, (uint32)b per relation: 12 bytes. The factor list of the side that is not batch checked is rebuilt from its norm for the relations found (on the GPU in the GPU build, along with the factoring of the checked side; the CPU build factors those norms on the CPU, which made a one-thread SNFS-220 run about 30 % slower, and costs more for larger norms).
- .3lp: 3LP candidates (see "Three large primes"). By default the 3LP candidates are handled on-line, but an option exists to write them to a .3lp file for later processing. Given as the relation file, a .3lp file runs only the second stage on its candidates.
- anything else: the GGNFS/msieve text format, a,b:rational primes:algebraic primes.
The list of a run can mix the formats.

The .ab format is meant for relation sets that are read from a hard disk. The GPU version often needs to read so many relations that the hard drive is the bottleneck, and it is faster to only store and read the a,b values and reconstruct the primes of the shared side that is known to be smooth.

Utilities\RelationsToBinaryFormat converts text and .bin files to .ab files. Binary files written by older versions of it can hold relations whose |a| is 2^31 or more with a wrong a (2^32 too large or too small): their factor lists do not match the norms, and NFS_factory leaves such relations out of the output (it checks the saved factor list of every relation it finds against the norm), but cannot find them. Converting such a file to .ab needs the polynomial to find the right a for each relation.

Polynomial file options
-----------------------

The polynomial file contains the polynomial pair and factorization parameters in a GGNFS format, and NFS_factory needs the polynomial pair, rlim/alim, lpbr/lpba and mfbr/mfba to run. If the file gives the number n, the polynomials are checked against it: the algebraic polynomial must be 0 at the root m (or -Y0/Y1) of the rational polynomial modulo n, and the run stops if it is not. Without n, the run says that it could not check. The batch smoothness checking will test the relations for all primes up to rlim/alim, and any remainder is checked for one, two or three large primes controlled by mfbr/mfba. lpbr/lpba of the other side (the side that is not batch checked) should be the large prime bound that the relations were sieved with. The GPU build rebuilds the factor lists of that side (for .ab files and "format: cado") with a batch check of its own, whose bound is at most 2^lpbr/2^lpba, and checks the bound against a sample of the relations, with an error message if they have larger primes. The CPU build factors the norm of that side of each relation found, without such a check. Both builds find the primes below 2^32, or below 2^lpbr/2^lpba if that is larger, so on the CPU the bound only matters above 32 bits; a relation whose norm on that side has a larger prime is left out, and counted in a message at the end of the run. rlim/alim of the other side is not used. lpbr and lpba can be up to 34 on either side (rlim/alim of the checked side must be below 2^32): large primes of more than 32 bits are split, checked and printed as the smaller ones are, on the GPU and on the CPU. 

One more parameter is required to control which polynomial should be checked for smoothness. Batch smoothness checking is done on the rational side if “side: 0” is specified in the polynomial file, and on the algebraic side if “side: 1” is specified.

A few optional parameters can also be given in the polynomial file:
- format: msieve (default), cado or keys. With "format: cado" all primes are printed on both sides of each relation, with multiplicity, as CADO-NFS requires. With "format: msieve" that factor list is printed as it was read (rebuilt for .ab files), after checking that its primes divide the norm, and small primes are left out, since msieve finds them itself. With "format: keys" only "a,b" of each relation found is written, without factoring it or rebuilding the other side. It is used for building a store of pairs (for example from the survivors of a siever), where only the smoothness of the checked side matters.
- print: primes smaller than this are not printed for the batch checked side (default 1000, which msieve handles). Not needed with "format: cado".
- maxa, maxb: relations with |a| larger than maxa, or b larger than maxb, are skipped. There is no limit by default.
- maxrels: stop after this many relations have been read from the relation file. Useful for testing and timing.
- treelevels: the maximum number of levels in the remainder tree (default 21). The number of levels is otherwise chosen from the size of the prime product and the relation values. Each level less halves the memory use of the tree, at some cost in speed. The GPU build uses at least 17 levels (a tree costs about as many kernel launches whatever its size), and then up to four levels more, as long as the memory of the GPU and of the computer still allows four batches in progress at once, unless pipeline is given: the root of the remainder tree, which costs about the same for every tree, is then shared by more relations. 
- 3lp: auto (default) or save. Only used when mfbr/mfba is more than 2 lpbr/lpba, see "Three large primes" below. auto processes 3lp remainders on-line, while save writes them to file for later processing.
- 3lpfile: the file that "3lp: save" appends the 3LP candidates to. The default is the output file name, followed by a dot, the name of the relation file and ".3lp".
- 3lptreelevels: the maximum number of levels in the remainder tree when running on a 3LP candidate file (default 22). treelevels is not used for such runs.
- pipeline: the number of batches in progress at once, each with its own tree. For GPU runs, the default is as many as fit in 70 % of the free memory of the GPU, up to 12, and in half of the free memory of the computer. For CPU runs the default is 1, which checks one batch at a time with no parallel trees; batchmsieve.py sets it to the number of trees plus 2, limited to half of the free memory of the computer. When setting this manually, it is usually best to have it 2 larger than the number of trees.
- trees: the number of threads that run the trees of a pipeline (default 2, and 3 with "format: keys"; at most pipeline - 1). The trees of several batches take turns on the GPU, so usually running more trees slows it down. On the CPU, where each thread runs a tree of its own, use about as many as there are cores.
- backend: how the product and remainder trees are computed. mpir (the default of the CPU build) uses MPIR's products. gpu (the default of the GPU build, and only available there) uses an integer number-theoretic transform on the GPU, from the int_ntt folder. ntt uses the same transform on the CPU, and computes the same numbers as the GPU in every node of the trees; it is much slower than MPIR, and is the reference for testing the GPU version. All of them give exactly the same relations.

Lines in a GGNFS/msieve relation file that cannot be parsed are skipped and counted, as is an incomplete last line, which a siever that is stopped may leave behind. A binary or .ab relation file that ends in the middle of a relation is also detected.


Three large primes
------------------

With mfbr/mfba larger than 2 lpbr/lpba (at most 3 lpbr/lpba), relations with three large primes on the batch checked side are also found. After the batch check against the primes up to rlim/alim, a remainder that is too large for two large primes, but at most mfbr/mfba bits, at least rlim^3/alim^3 and composite, can be the product of three large primes. These remainders are the 3LP candidates. Typically less than 1 % of them are relations, so instead of factoring each of them, they are batch checked in a second stage against the product of all primes below 2^lpbr/2^lpba. Since that prime product is large (290 Mbit for 2^29 and a degree 4 polynomial, which takes 10 to 20 seconds to set up), the second stage is run when enough candidates have been collected to fill its remainder tree, which with treelevels 20 is about 500000 candidates.

The second stage costs less per candidate when its tree is full, and a run on a small relation file may end with a small, and therefore expensive, last batch of candidates. Saving the candidates and checking them together avoids that. A run on a candidate file can also use a larger tree, since such runs are few and do not run in parallel with many others: up to 3lptreelevels (default 22) levels. For lpba 29, 22 levels hold about 2 million candidates, needs about 2 GB of memory, and was about 20 % faster on the second stage than 20 levels.

The candidate file has the binary relation format, with the remainder added to each relation as two 64-bit numbers (low 64 bits first). Candidates from .ab files are saved without primes, and the factor list of their other side is rebuilt when they are checked. Candidates whose |a| is 2^31 or more do not fit, and are counted as skipped.

The largest candidates are the least likely to be products of three primes below 2^lpbr/2^lpba, so mfbr/mfba a few bits less than 3 lpbr/lpba keeps most of the 3LP relations for a much smaller cost. For an SNFS-240 polynomial with lpba 29 and alim 2^29/20, a sample of 8.4 million relations gave:

  mfba   candidates   3LP relations   cost of 3LP (first and second stage)
   87     508350       2543            13.1 Gcycles
   86     452407       2533            12.5 Gcycles
   85     399754       2493            10.3 Gcycles
   84     350156       2377             9.4 Gcycles
   83     303519       2151             8.6 Gcycles
   82     260064       1847
   81     219025       1428

The cost does not include setting up the prime product of the second stage, about 20 Gcycles per run whatever mfba is. For comparison, the whole run without 3LP took about 97 Gcycles and found 19587 relations, about 5 Mcycles per relation. The last few bits cost much more than that per relation found: going from 85 to 87 bits costs more than 50 Mcycles per extra relation, and from 84 to 85 about 8 Mcycles. mfba = 3 lpba - 3 (84 for lpba 29) is a reasonable choice, or 3 lpba - 2 when more relations are worth more CPU time. Without 3LP, use mfbr/mfba = 2 lpbr/lpba as before.

At the end of a run, the program prints how the time was spent on the different steps, and the peak memory use. Each step is given in Gcycles (of the processor's time stamp counter) and as a share of the time of the whole run. The time of a step is added up over the threads doing it, and with a pipeline several threads work at once (the reader, the trees, and the threads of the checks, whose time in the GPU build is mostly waiting for the GPU), so a step can take more than 100 %, and the shares add up to more than 100 %. The waits of the pipeline show what limits the run, and so does the last part of the profile, which follows a batch through the pipeline: the average time in ms that a batch waited for a thread of the trees, was in the trees, waited for the GPU to check its cofactors and to factor its relations, and waited for its turn (and the same for the batches of the other side's norms). The stage where a batch waits longest holds the batches in progress: the trees, normally, which a batch then waits for several times as long as it is in them.


Parameter selection
-------------------

Selecting good parameters is important for the best possible performance of the NFS algorithm. There has been some work described at mersenneforum for several sizes of the shared polynomial, but good parameters are still an open question. Thus, if you intend to use this code you may have to start by figuring out good parameters for the factorizations you intend to perform. While I cannot help providing good parameters, I can give a few considerations for some of the parameters.

The two main parameters to choose are the polynomial degree and the large prime bounds/factor-base limits. By choosing the degree of the algebraic polynomial, it is possible to affect the work required to sieve for relations and for batch-checking them. As an example, consider the factorization of several numbers sharing a rational polynomial, but with different algebraic polynomials. Choosing a low degree for the algebraic polynomials will make it more expensive to sieve for rational relations, and larger factor base will be required on the rational side. However, the norms on the algebraic side will be smaller and more likely to factor over the factor base. As a result, fewer numbers need to be tested for smoothness, making this part faster. It may also be possible to somewhat reduce the factor base bound on the algebraic side, which will further speed up the batch smoothness checking. In total, this will make the sieving step harder and the batch smoothness step easier. If there are a lot of numbers to factor, this is worthwhile, since the sieving cost will be amortized across all numbers. This will also ensure that fewer relations need to be stored, which can potentially save a lot of storage memory. 

The size of the factor base needs to be set so that the sieving step can find enough relations to factor all numbers you intend to factor. This will require identifying the worst-case polynomial for your numbers and assessing its smoothness probability when batch-factoring the relations. 


Implementation details
----------------------

The core of NFS_factory is an implementation of Bernstein’s batch smoothness checking algorithm using remainder trees. It also uses scaled remainder trees, to replace divisions/modulo operations with multiplies, which should further increase the speed. The large integer arithmetic is done using MPIR, which, apart from CUDA for the GPU build, should be the only dependency of the code on external libraries. To calculate the homogeneous polynomial values/norms for the relations, I have recycled some polynomial code I wrote earlier.

Once the remainder tree has been calculated, any remainders that are at most mfbr/mfba bits are checked to see if they give a 1LP, 2LP or 3LP relation. 2LP remainders are split with Pollard rho in native arithmetic (64-bit, or two 64-bit limbs for larger ones), with tinyqs as a fallback, and 3LP candidates are batch checked in a second stage (see "Three large primes"). On the GPU build, most of this is done on the GPU. Every valid relation that is found by NFS_factory is then fully factored with trial division and Pollard rho in native arithmetic up to 128 bits, and Pollard rho with MPIR above that (Smooth_factor.cpp).


Credits
-------

The implementation of the original batch smoothness checking has been inspired by the same algorithms used in msieve and CADO-NFS.

A big thanks to all the people of mersenneforum, surprisingly much of what I know about integer factorization comes from your discussions, and the patient explanations you have provided to various questions over the years.


References
----------

The original idea by D. Coppersmith to save relations to be used in later factorizations is in his paper: D. Coppersmith, Modifications to the number field sieve, Journal of Cryptology 6(3), 169–180 (1993).

The first successful implementation of Coppersmith’s factorization factory that I know of is found in: T. Kleinjung, J. Bos and A. Lenstra, Mersenne factorization factory, ASIACRYPT 2014

The batch smoothness checking algorithm is described in: D. Bernstein, How to find smooth parts of integers, (2004).

The idea of scaled remainder trees is described in: D. Bernstein, Scaled remainder trees, (2004).

This code has greatly been inspired by and intended to work together with msieve by Jason Papadopoulos. It can be found at https://sourceforge.net/projects/msieve/

The code has also taken some inspiration from CADO-NFS, found at https://cado-nfs.gitlabpages.inria.fr/

The code is also intended to work together with the lattice siever by J. Franke and T. Kleinjung, the source code can be found in the GGNFS code by C. Monico, which can be found at https://sourceforge.net/projects/ggnfs/


