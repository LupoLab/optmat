# Solids

Solid models provide the complex index at their stated reference conditions. Read
the common interface and conventions first, then the chapter for the material of
interest. For an anisotropic crystal, the optical axis is part of the model choice; a
nonlinear crystal joins its axes and its quadratic tensor in {doc}`/second_order`.

The {doc}`/quickstart` evaluates fused silica, a crystal, and a metal. These chapters
explain their sources, ranges, and limitations, including silica's nonlinear
response. The next step in the guide is {doc}`/propagation`.

```{toctree}
:maxdepth: 1

../solid
../silica
../silicon
../crystals
../second_order
../metals
../films
```

See the {doc}`solid gallery </auto_gallery/solids/index>` and the reference
interfaces {mod}`optmat.solid.models.registry`, {mod}`optmat.solid.kerr`,
{mod}`optmat.solid.birefringence`, {mod}`optmat.solid.bundle`,
{mod}`optmat.solid.crystal` and {mod}`optmat.solid.films`.
