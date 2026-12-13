# Matrix multiplication over GF(2)

This collection gives **38 verified upper bounds** on the tensor rank of
rectangular matrix multiplication over the two-element field. For example,
the certificate for [19 × 25 × 28](coefficients/19x25x28.txt.gz) uses
7,331 scalar multiplications to multiply a 19 × 25 matrix by a 25 × 28 matrix.

[Browse all shapes and counts](index.tsv). Each entry gives one explicit
decomposition. The counts make no claim of optimality or priority and apply
only to GF(2).

## Verify the collection

Run the following from the checkout with Ruby 3 or later. Only the standard
library is needed. Verification works offline.

```sh
ruby verify.rb
```

The checker validates the SHA-256 of each compressed file and tests the
complete tensor identity, including all coefficients that must vanish.
It exits with a nonzero status if a check fails.

## Read a certificate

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

These certificates include modified mathematical data. Credit goes to the
creators and contributors listed in the linked project notices, which also
identify the original sources, prior modifications and applicable terms.

- [matmul-explicit-schemes](https://github.com/avivorly/matmul-explicit-schemes/tree/18279ccac838ff48c67eeb7e88b111411b8991bc)
  and its [attribution notice](https://github.com/avivorly/matmul-explicit-schemes/blob/18279ccac838ff48c67eeb7e88b111411b8991bc/NOTICE).
  See also the notices for
  [r13](https://github.com/avivorly/matmul-explicit-schemes/blob/18279ccac838ff48c67eeb7e88b111411b8991bc/r13/NOTICE),
  [r15](https://github.com/avivorly/matmul-explicit-schemes/blob/18279ccac838ff48c67eeb7e88b111411b8991bc/r15/NOTICE),
  [r18](https://github.com/avivorly/matmul-explicit-schemes/blob/18279ccac838ff48c67eeb7e88b111411b8991bc/r18/NOTICE)
  and [r19](https://github.com/avivorly/matmul-explicit-schemes/blob/18279ccac838ff48c67eeb7e88b111411b8991bc/r19/NOTICE).
- [matmulcatalog](https://github.com/solven-eu/matmulcatalog),
  its [authors and notices](https://github.com/solven-eu/matmulcatalog/blob/f6a5e54924db3343d8ca050a009189568eee414e/NOTICE)
  and its [scheme collection](https://github.com/solven-eu/matmulcatalog_schemes/tree/76e214676c8441f56b24a07fef37c25c6e3f659d).
- [FastMatrixMultiplication](https://github.com/dronperminov/FastMatrixMultiplication/tree/7f37bf8c87bc4cba5f0ab3a0a426ee5b833d6ee7),
  [fmm-schemes](https://github.com/MerlijnW70/fmm-schemes/tree/e4c499ff6bd5ac7d7d58d35eccce9947c56888ec),
  [AlphaTensor](https://github.com/google-deepmind/alphatensor)
  and [AlphaEvolve](https://github.com/google-deepmind/alphaevolve_results).

The first two projects publish their own data under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
Third-party contributions retain their respective terms.
