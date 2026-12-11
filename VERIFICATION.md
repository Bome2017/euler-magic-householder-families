# Householder Families of Proper Euler Magic Matrices

Sanjit Singh Mehat · Independent Researcher

The [published December 6 supplement](https://github.com/Bome2017/euler-magic-householder-families/tree/a36f6ff0eb1192a540246ba8a96f2a1f0a527930) forms the basis of this edition. The supplement contains the verification code, exact polynomial data, integer witnesses and expected output.

## Reproduce the certificates

With Python 3.9 or later and SymPy installed, run the following from the repository root.

```sh
cd supplement
python3 -B verify_all.py
```

The order-five Householder family and its coefficient data are due to Peter Müller (personal communication, September 2026). The paper develops the extension to every order at least eight.

The two original generator files are in `supplement/september/`. The replay checks their SHA-256 digests, regenerates the thirteen finite records and compares them with the supplied polynomial coordinates. An independent verifier then multiplies the Householder matrices directly. The finite records use zero-based indices and list coordinates in ascending powers of the parameter. The integer matrices at parameter 2 have been divided by their content.

The scripts in `supplement/theorem-b/` check the signed cell comparisons in the four-block model by two exact methods. The script in `supplement/proposition-4/` expands the block and centre contributions symbolically. The expected output of the combined run is in `supplement/verification.log`.
