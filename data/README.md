# Data Directory

This directory is reserved for provenance-documented lunar-regolith and thermochemical data.

## Suggested layout

```text
data/
├── raw/
├── processed/
├── external/
└── README.md
```

Do not add data until its source, version, licence, units, and permitted use have been checked.

For each dataset, add an entry containing:
- Name and source.
- DOI or stable URL.
- Version and access date.
- Licence.
- Composition basis and units.
- Processing steps.
- Known limitations.

Large or restricted datasets should remain external; provide retrieval instructions instead of committing them.
