# Contributed Models

Models in this directory are contributed, experimental, specialized, or otherwise
not part of the supported model set. They are useful examples and may be used in
research workflows, but they are not maintained to the same stability standard
as the generators in `models/`.

Enable contributed generators when configuring the [CMake build](../../README.md#contributed-models)
with `-DMPTK_BUILD_CONTRIB_MODELS=ON`. From that build directory, use the
following targets.

- `cmake --build . --target contrib-models` builds every `*.cpp` file directly
  in this directory.
- `cmake --build . --target tools all-models` builds the supported models,
  contributed models, and tools.

## Conventions

- Files under `models/contrib/non-functional/` are intentionally excluded from
  auto-discovery and may be incomplete or kept only for reference.
- Contributed models are not required to have integration tests.
- Promotion from `models/contrib/` to `models/` should include at least
  contract/smoke coverage and a convention check for descriptions, operators,
  and help text.
- Physics-sign or Hamiltonian-convention changes should not be made casually;
  add a small reference calculation first where practical.
