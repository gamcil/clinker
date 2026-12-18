---
name: clinker-figure
description: Create, inspect and edit Clinker gene-cluster figures from annotation files or a .clinker project using the local headless figure session.
---

Find the Clinker checkout using `CLINKER_REPO` if set, or the current workspace if it contains `web/scripts/figure-session.mjs`. If neither is available, ask for its location. Read that checkout's `web/scripts/figure-session.md` for setup, the JSON-lines protocol, inspection, edit operations and API boundaries. Run its `web/scripts/figure-session.mjs`; keep one process running across user requests and previews, sending one request per line and waiting for its response before the next. Do not reopen a project between edits. Save the final project and SVG when the user is finished; reopening for verification uses a separate session and loses undo history.

Analyse the supplied files or open the project. Inspect relevant regions, loci, genes, groups, tree nodes or domains before editing; use exact IDs and relationship filters, and ask the user to resolve genuinely ambiguous targets. Query links by gene, cluster pair or link ID instead of expanding the complete link set. Trim to explicit gene boundaries when the user specifies which genes to retain: the general trim command only trims to the outermost genes.

Use `patch` for supported data, tree and annotation edits; consult the installed Clustermap schemas referenced in the session guide. A patch is atomic, but separate requests are not: earlier successful edits remain if a later command fails. Use scoped gene labels for gene names or homology groups; SBOL markers are locus-track features, not gene labels. Anchor on a specific gene and its matches; membership in the same homology group alone does not guarantee anchoring. Check every response and use a figure or viewport PNG for review. Full-figure previews fit to a bounded image, so compare `plot.scaleFactor` rather than apparent PNG size when verifying gene scale. Preserve requested output files and avoid overwriting existing ones inadvertently.

The session guide maps figure operations, inspection and export to the JSON protocol and identifies browser-only Clustermap methods that the session does not expose. Use `visible: true` for visible regions or links; other inspections describe the underlying data. Do not assume a browser-only method is available as a session command.
