# Matrix multiplication certificates over GF(2) and ℚ

This repository contains [38 binary certificates](index.tsv) and
[13 exact schemes over the rationals](matmulcatalog-index.json).
Each file gives an upper bound on the number of scalar products needed
to multiply an `n × m` matrix by an `m × p` matrix. The counts make no
claim of optimality or priority.

## Exact schemes over ℚ

The [catalog index](matmulcatalog-index.json) follows the
[matmulcatalog contribution format](https://github.com/solven-eu/matmulcatalog/blob/master/CONTRIBUTING.md).
All 13 schemes work over ℚ. The five integer schemes also work over ℤ.
The class describes the coefficients in the linked file.

| Shape | Products | Class |
|---|---:|---|
| [2 × 22 × 29](schemes/2x22x29_m899_Q.json.gz) | 899 | `Q` |
| [3 × 19 × 24](schemes/3x19x24_m991_Z.json.gz) | 991 | `Z` |
| [3 × 19 × 27](schemes/3x19x27_m1120_Q.json.gz) | 1,120 | `Q` |
| [3 × 19 × 29](schemes/3x19x29_m1204_Q.json.gz) | 1,204 | `Q` |
| [3 × 19 × 30](schemes/3x19x30_m1245_Q.json.gz) | 1,245 | `Q` |
| [3 × 20 × 23](schemes/3x20x23_m999_Q.json.gz) | 999 | `Q` |
| [3 × 21 × 23](schemes/3x21x23_m1049_Q.json.gz) | 1,049 | `Q` |
| [3 × 28 × 31](schemes/3x28x31_m1826_Q.json.gz) | 1,826 | `Q` |
| [4 × 11 × 29](schemes/4x11x29_m866_Z.json.gz) | 866 | `Z` |
| [5 × 7 × 23](schemes/5x7x23_m568_ZT.json.gz) | 568 | `ZT` |
| [5 × 7 × 24](schemes/5x7x24_m582_ZT.json.gz) | 582 | `ZT` |
| [5 × 7 × 25](schemes/5x7x25_m617_Z.json.gz) | 617 | `Z` |
| [11 × 28 × 29](schemes/11x28x29_m5160_Q.json.gz) | 5,160 | `Q` |

* `ZT` uses only −1, 0 and 1.
* `Z` uses integers.
* `Q` includes fractions.

Each compressed JSON file contains `n = [n, m, p]`, the product count
`m`, and three arrays of sparse rows named `u_sparse`, `v_sparse` and
`w_sparse`. Each entry is a zero-based `[position, coefficient]` pair.
Rows with the same number describe one product. Multiply the two input
linear forms and add the result to the output with the weights in the
third row. The inputs use row-major order. The output uses column-major
order, so C[i,k] has position `k*n+i`.

Read JSON integers at arbitrary precision and fractions such as `"-1/8"`
as exact rationals. In particular, the 2 × 22 × 29 file contains integers
that lose precision in a double.

### Verify the catalog

Run with Python 3.9 or later. The checker uses only the standard library
and works offline. Use `--jobs 1` to limit memory use.

```sh
python3 verify_catalog.py
```

The checker validates the index, both SHA-256 hashes per file and the
coefficient class. It checks every coefficient of the matrix multiplication
tensor with exact integer arithmetic, including all entries that must vanish.

## Binary certificates over GF(2)

The [binary index](index.tsv) lists the 38 GF(2) certificates.
These files use a separate mask format and a separate verifier.
Run with Ruby 3 or later and the standard library.

```sh
ruby verify.rb
```

The checker validates each compressed file’s SHA-256 hash and the full
tensor identity modulo 2.

For shape `n x m x p`, the matrices are A of size n × m, B of size m × p
and C of size n × p. Each gzip file contains one triple of lowercase
hexadecimal masks `u v w` per line, in increasing numeric tuple order.
The number of triples is the rank upper bound in the index.

Each mask selects entries of its matrix in row-major order. Bit zero is the
top-left entry. With zero-based indices, bit `i*m+j` of u selects A[i,j],
bit `j*p+k` of v selects B[j,k] and bit `i*p+k` of w selects C[i,k].
Starting with a zero output, multiply the XOR of the selected A entries by
the XOR of the selected B entries. XOR that bit into every selected C entry.
After all triples, C equals AB over GF(2).

## Credits

These certificates include modified mathematical data from Aviv Orly,
Andrew Perminov and other contributors. Credit goes to the
creators and contributors listed in the linked project notices, which also
identify the original sources, prior modifications and applicable terms.

- [matmul-explicit-schemes](https://github.com/avivorly/matmul-explicit-schemes/tree/18279ccac838ff48c67eeb7e88b111411b8991bc)
  and its [attribution notice](https://github.com/avivorly/matmul-explicit-schemes/blob/18279ccac838ff48c67eeb7e88b111411b8991bc/NOTICE).
  See also the notices for
  [r12](https://github.com/avivorly/matmul-explicit-schemes/blob/18279ccac838ff48c67eeb7e88b111411b8991bc/r12/NOTICE),
  [r13](https://github.com/avivorly/matmul-explicit-schemes/blob/18279ccac838ff48c67eeb7e88b111411b8991bc/r13/NOTICE),
  [r15](https://github.com/avivorly/matmul-explicit-schemes/blob/18279ccac838ff48c67eeb7e88b111411b8991bc/r15/NOTICE),
  [r18](https://github.com/avivorly/matmul-explicit-schemes/blob/18279ccac838ff48c67eeb7e88b111411b8991bc/r18/NOTICE)
  and [r19](https://github.com/avivorly/matmul-explicit-schemes/blob/18279ccac838ff48c67eeb7e88b111411b8991bc/r19/NOTICE).
- [matmulcatalog](https://github.com/solven-eu/matmulcatalog),
  its [authors and notices](https://github.com/solven-eu/matmulcatalog/blob/f6a5e54924db3343d8ca050a009189568eee414e/NOTICE)
  and its [scheme collection](https://github.com/solven-eu/matmulcatalog_schemes/tree/76e214676c8441f56b24a07fef37c25c6e3f659d).
- [FastMatrixMultiplication](https://github.com/dronperminov/FastMatrixMultiplication/tree/7f37bf8c87bc4cba5f0ab3a0a426ee5b833d6ee7)
  and its [MIT notice](NOTICE),
  [fmm-schemes](https://github.com/MerlijnW70/fmm-schemes/tree/e4c499ff6bd5ac7d7d58d35eccce9947c56888ec),
  [AlphaTensor](https://github.com/google-deepmind/alphatensor)
  and [AlphaEvolve](https://github.com/google-deepmind/alphaevolve_results).

Aviv Orly’s collection and matmulcatalog publish their own data under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
Third-party contributions retain their respective terms.
