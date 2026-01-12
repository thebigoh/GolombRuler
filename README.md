# GolombRuler
Code for computing g-Golomb Rulers, and related optimization problems

## Definitions
A g-Golomb Ruler is a set of integers for which no positive integer is a difference in more than g distinct ways. Also called g-thin sets. If g=1, these are also called B_2-sets, B_2-sequences, Babcock sequences, and Sidon sets.

G_{-}(g,k) is the minimum N such that there is a g-Golomb ruler contained in [0,N].

## Examples

For g=1, see OEIS A003022 (https://oeis.org/A003022).

For g=2, the first several examples are:

| k  | G₋(2,k) | Witness Set A
|----|---------|--------------------------------------
| 1  | 0       | [0]
| 2  | 1       | [0, 1]
| 3  | 2       | [0, 1, 2]
| 4  | 4       | [0, 1, 2, 4]
| 5  | 6       | [0, 1, 3, 5, 6]
| 6  | 9       | [0, 1, 3, 5, 8, 9]
| 7  | 13      | [0, 1, 3, 7, 8, 11, 13]
| 8  | 18      | [0, 1, 2, 6, 10, 13, 16, 18]
| 9  | 23      | [0, 1, 2, 7, 11, 15, 18, 21, 23]
| 10 | 29      | [0, 1, 2, 6, 11, 14, 18, 21, 27, 29]
| 11 | 36      | [0, 1, 5, 13, 16, 19, 26, 28, 30, 35, 36]
| 12 | 44      | [0, 1, 2, 9, 12, 16, 22, 27, 35, 39, 41, 44]
| 13 | 53      | [0, 1, 3, 7, 12, 21, 26, 34, 36, 42, 49, 52, 53]
| 14 | 63      | [0, 1, 2, 5, 14, 20, 28, 36, 39, 46, 52, 56, 61, 63]
