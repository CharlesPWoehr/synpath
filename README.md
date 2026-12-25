# SynPath — Organic Synthesis Route Explorer

A desktop-first educational web app that searches for multistep organic transformations between molecular structures. It uses **explicit graph rewriting and breadth-first search**, not a language model generating a plausible-looking answer.

## Try it

Open `index.html` in a desktop browser. The standalone release works offline (no account, API key, server, or network needed). 
1. Draw the starting material and target on the hexagonal grids. Click a grid line to draw a bond, drag between vertices, or select a vertex and then another vertex to extend a molecule. Use the bond-order tools, atom tools, six-membered ring tool, erase, and undo. A neutral subset of SMILES is also supported.
2. Select a search depth and optionally enable/disable reaction rules in the Reaction Library.
3. Select **Find synthesis**. Results include each intermediate, the graph transformation, reaction family, and number of distinct states explored. Copy the route summary if needed.

### Included demonstrations

| Starting material | Target | Expected shortest modeled route |
| --- | --- | --- |
| Ethene (`C=C`) | Acetic acid (`CC(=O)O`) | Hydration → alcohol oxidation → aldehyde oxidation |
| Cyclohexene (`C1=CCCCC1`) | Cyclohexanone (`O=C1CCCCC1`) | Hydration → alcohol oxidation |
| Propanal (`CCC=O`) | Butan-2-ol (`CCC(O)C`) | Carbonyl methyl addition |
| Methyl acetate (`CC(=O)OC`) | Ethanol (`CCO`) | Ester hydrolysis → acid reduction |

## Architecture

- **Molecular model:** an undirected labeled graph of heavy atoms and bonds. Neutral atom valences determine implicit hydrogens.
- **Reaction rules:** 22 named, inspectable transformations across additions, reductions, oxidations, eliminations, substitution, acyl substitution, hydrolysis, and C–C bond formation. Each identifies a local structure and returns candidate product graphs.
- **Identity:** a graph-refinement fingerprint buckets candidates; an exact labeled-graph isomorphism algorithm verifies equivalence inside buckets. This prevents different drawing order or symmetric sites from producing duplicate structures.
- **Search:** breadth-first traversal of the reaction network, tracking parent edges to reconstruct a shortest modeled route. Search is bounded by step count, atom count, state budget and time. A bounded/no-route result is not a proof of impossibility.
- **Interface:** native SVG molecule rendering and honeycomb sketching; all graph computation happens client-side in JavaScript.

## Source map

| File | Purpose |
| --- | --- |
| `chem.js` | Graph data, implicit hydrogens, validation, SMILES subset and graph identity |
| `reactions.js` | Rule definitions and product generation |
| `search.js` | Bounded breadth-first traversal and route reconstruction |
| `layout.js` | Hex-grid geometry and molecule layout |
| `editor.js` | Molecular drawing interaction and SVG output |
| `app.js` | UI state, examples, search and results |
| `style.css` | Desktop-focused, responsive visual system |
| `index.html` | Standalone browser release; contains bundled source |
| `template.html` | Editable HTML source for the release |
| `build.mjs` | Dependency-free standalone release builder |
| `chem.test.js` | Regression tests for reaction families, validation, graph identity and multistep search |

## Develop and test

Requires Node.js 18+; no external dependencies.

```sh
npm test
npm run build
```

Then open `index.html` directly in a browser. For GitHub Pages, serve the repository root as a static site.

## Scientific limitations

This is a **teaching model**, not a synthesis recommendation system or a laboratory procedure.

- Supports neutral connected molecules of up to 22 heavy atoms using C, O, N, S, F, Cl, Br and I. No aromatic rings, charges, explicit hydrogen atoms, stereochemistry, isotopes, salts or disconnected inputs.
- Selected first- and second-semester introductory organic chemistry net transformations only. Methyl addition and methyl ester formation use simplified external building blocks; hydrolysis may retain only the acyl fragment.
- Does not account for competing reactions, protecting groups, stereoselectivity, kinetics, yields, thermodynamics, detailed reagents, hazards or laboratory feasibility. A found route needs manual chemical validation.
- The rule library can be extended with new graph patterns and individual tests.

### Educational references

- John McMurry, *Organic Chemistry*, OpenStax, [Chapter 8: alkene reactions](https://openstax.org/books/organic-chemistry/pages/8-summary-of-reactions)
- [Chapter 9: alkyne reactions](https://openstax.org/books/organic-chemistry/pages/9-summary-of-reactions)
- [Section 17.4: carbonyl reduction](https://openstax.org/books/organic-chemistry/pages/17-4-alcohols-from-carbonyl-compounds-reduction)
- [Section 17.7: alcohol oxidation](https://openstax.org/books/organic-chemistry/pages/17-7-oxidation-of-alcohols)

AI-assisted software project. Chemical assumptions and search outcomes should be independently reviewed and validated before classroom or portfolio use.
