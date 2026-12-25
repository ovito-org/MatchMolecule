# Match Molecule
Match parts of molecules using SMILES like query strings.

## Description / Examples
This modifier allows you to select sections of molecules using query strings. The queries employ a simplified version of SMILES, [SMILES](https://en.wikipedia.org/wiki/Simplified_Molecular_Input_Line_Entry_System),
where molecules are defined using strings.

![Smile explanation image](https://upload.wikimedia.org/wikipedia/commons/0/00/SMILES.png)
> Original by Fdardel, slight edit by DMacks, CC BY-SA 3.0 <http://creativecommons.org/licenses/by-sa/3.0/>, via Wikimedia Commons

### Selecting linear molecules
For example, the string HOH defines the water molecule (H-O-H).

### Adding side chains
Use parentheses `()`, To define more complex molecules. To select the submolecule:
``` 
  O
   \
     N - C - C -
   /
H-O
```
you might use the query string `ON(OH)CC`, where `(OH)` indicates a side chain branching off from the preceding `N` atom.

### Selecting multi-letter elements
To select this group of atoms:
```
- C - Fe -
  |   |
  H   O
      |
      H
```
you could use the query `C(H)"Fe"(OH)`. Names that are not a single letter followed by lowercase letters, such as `"C5'"` or `"1"`, must be enclosed in single `'` or double quotes `"`. Quotes are optional for chemical elements like `Fe`. An equivalent formulation would be `C(H)"Fe"OH`.

### Adding wildcards / placeholders
Use the `?` wildcard to match multiple sub-molecules. For instance, `H?H` matches both the `H-O-H` and `H-N-H` molecules (and any other molecule where two `H` atoms are connected by a single bridge atom).

### Adding conditions to an atom
Square brackets describe a single atom using one or more conditions:

| Syntax           | Meaning                                                                       |
|------------------|-------------------------------------------------------------------------------|
| `[N,O]`          | N or O                                                                        |
| `[!H]`           | Anything except H                                                             |
| `[type=1]`       | Particle type with the numeric ID 1. This also works for types without a name |
| `[bonds=2]`      | Any atom with exactly 2 bonds                                                 |
| `[O;bonds=2]`    | O with exactly 2 bonds                                                        |
| `[N,O;bonds<=3]` | N or O, with at most 3 bonds                                                  |

- `!` (not) is applied first, then `,` (or), then `;` (and). To exclude several types use `[!N;!O]`.
- `type` and `bonds` can be compared using `=`, `!=`, `<`, `<=`, `>`, and `>=`.
- `bonds` counts all bonds of the atom in the structure, not only those in the query. For example, `HOH` also matches part of
  an H<sub>3</sub>O<sup>+</sup> ion, while `H[O;bonds=2]H` only matches water.
- Atom types named `type`, `bonds`, or `select` need to be enclosed in quotes.
- Ring tags (see below) are placed after the bracket: `[N;bonds=3]1CCCC1`.

### Choosing which atoms to select
By default, all atoms and bonds of a match are selected. Add `select` to the brackets of one or more atoms to select only those.
The rest of the query still has to match. For example, `O[C;select]O` selects only the C atom of each O-C-O group.

- Bonds of the query are selected if both of their atoms are marked: `O[C;select][O;select]` selects one C-O bond.
- `select` is separated from other conditions by `;`, for example `[N,O;bonds=2;select]`. `[select]` marks an atom of any type.

### Creating additional bonds
This syntax can be limiting, so you might need to manually add bonds to your string. To select this group of atoms:
```
- C - N 
    /   \*
   C      C - C -
   \     /
    C - C
```
Use `CNCCCCC` to select all atoms in this sub-molecule. This would give you the following selection:
```
- C - N 
    /   
   C      C - C -
   \     /
    C - C
```
where one ring closing bond is missing. Numerical tags can be used to include this bond (marked with `*` in the initial image). The query string `CN1CCCC1C` correctly selects all atoms and bonds shown in the image, including the bond marked with `*`:
```
- C - N1
    /   \*
   C      C1 - C -
   \     /
    C - C
```
The two atoms tagged with the same number will be linked, here `N1` and `C1` both having numerical tag `1`. Tags are single digits. As in SMILES, a tag can be reused once its ring is closed, e.g. `C1CC1C1CC1`.

### Application selecting O-C-O
To select all O-C-O groups in this molecule:
![oco_example_1](examples/Example_01_01.png)
the following query string `OCO` can be used:
![oco_example_2](examples/Example_01_02.png)
This example can be found in *examples/MatchMolecule_01.ovito* and *examples/MatchMolecule_01.py*.

### Application selecting rings and bridge atoms
To select all 5 rings containing 4 C and 1 N atom from this structure:
![ring_example_1](examples/Example_02_01.png)
The query string `N1CCCC1` can be used:
![ring_example_2](examples/Example_02_03.png)
Here the `N1` and `C1` tags have to be used to ensure that the ring is closed. The position of the closing bond is not unique.

Alternative to select:
```
C
 \
   N - C
 /
C
```
The query string `CN(C)C` can be used. The resulting selection is shown here:
![ring_example_3](examples/Example_02_02.png)

These two examples can be found in *examples/MatchMolecule_02.ovito*, *examples/MatchMolecule_02.py*, *examples/MatchMolecule_03.ovito*, and *examples/MatchMolecule_03.py*.

## Parameters 

| GUI name             | Python name       | Description                                                       | Default value |
|----------------------|-------------------|-------------------------------------------------------------------|---------------|
| **Query**            | `query`           | Query string used to select atoms and bonds.                      | `""`          |
| **Select particles** | `selectParticles` | Create a selection for the particles defined by the query string. | `True`        |
| **Select bonds**     | `selectBonds`     | Create a selection for the bonds defined by the query string.     | `True`        |


## Output attributes

| Attribute                                 | Description                                                                                         |
|-------------------------------------------|-----------------------------------------------------------------------------------------------------|
| `MatchMolecule.Match.Count`               | Number of matches. A group of atoms counts once, even if a symmetric query fits it in several ways. |
| `MatchMolecule.Particles.Selection.Count` | Number of selected particles. Only available if **Select particles** is enabled.                    |
| `MatchMolecule.Bonds.Selection.Count`     | Number of selected bonds. Only available if **Select bonds** is enabled.                            |

## Installation
- OVITO Pro [integrated Python interpreter](https://docs.ovito.org/python/introduction/installation.html#ovito-pro-integrated-interpreter):
  ```
  ovitos -m pip install --user git+https://github.com/ovito-org/MatchMolecule.git
  ``` 
  The `--user` option is recommended and [installs the package in the user's site directory](https://pip.pypa.io/en/stable/user_guide/#user-installs).

- Other Python interpreters or Conda environments:
  ```
  pip install git+https://github.com/ovito-org/MatchMolecule.git
  ```

## Technical information / dependencies
- Tested on OVITO version 3.10.6

## Contact
- Daniel Utt (utt@ovito.org)
