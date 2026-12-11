# Provenance of version 1.0.0

Sanjit Singh Mehat, Independent Researcher, is the author of the manuscript. This edition includes the evidence needed to check its claims. The source identifiers below record the lineage of the selected files. [Citation metadata](../CITATION.cff) · [AI-use disclosure](../AI_USE.md)

| Material | Source record |
|---|---|
| Duet elliptic models, witnesses, verification code and historical pairing logs | Source commit `5aa0d9ef70ac25d9cb49d4ea08addeff99b7a6f9`, Git tree `fad90128601fabb7a69dc84a2eb18255bffb20bc`. The tree was imported at research commit `3d0b8cf59a6a05e466ce5484aa228670ab4c5797`. The selected source files are distributed in [sources/duet](../sources/duet/). |
| ChatGPT paired-cycle checker | The supplied file has SHA-256 `617960a750ec44efa6009e37af753a41f4d221d9d5d78e8c366072b83aaa42c5`. [Checker](../sources/chatgpt/hadamard_euler_paired_cycles.py) |
| ChatGPT larger-order modular checker | The supplied file has SHA-256 `39467bd24e3050f26ab57c839ece5c30afe0f4c7dd54d4ede63f452a8ac91bc3`. The replay passes the certificate directory explicitly so the checker compares the supplied Duet inputs. [Checker](../sources/chatgpt/hadamard_euler_genus_one_modular.py) |
| Differential, rational secant and order-12 and order-20 elliptic reconciliation | The combined research snapshot preceding the larger Duet import is `11d8027bacfb5aed2239acadcb252939d7929dd9`. |
| Five-model prescribed-window result and combined replay | Research snapshot `39c5a0e15d6e1a2f4347190e396ef3f1616fd6ee` contains the manuscript, the fixed-input Python runner, the Lean sources and the supplementary checks preceding this edition. |

## Verification history

The research development passed the fixed-input Python replay and a clean Lean 4.32.2 build with kernel and axiom checks on 45 named declarations. The Lean statements cover the finite differential and paired-order calculations, rational unit-circle identities and secant algebra. The elliptic group calculations, bounds, conic specializations and concrete matrix checks have separate computational or written evidence. The historical pairing logs document earlier enumerations. The supplement replay reads fixed inputs.

The version 1.0.0 preparation compared 81 listed Python verification scripts, Lean sources, JSON inputs and receipts, compressed comparison table, logs and dependency files against the research snapshot above. All 81 matched byte for byte. This count excludes the edition’s ZIP builder. The edition checks cover file identity, manuscript compilation and archive integrity. The historical mathematical replay and its scope are attributed to the research development. Readers can repeat the checks on this edition using the supplied commands. [Replay instructions](README.md) · [Lean scope](../formal/README.md)

The archive’s internal SHA-256 list identifies the exact bytes of every listed file, including the publication metadata and license notices. Its detached checksum identifies the entire ZIP. [Payload list](FILES.txt) · [License scope](../LICENSE.md) · [Third-party notices](../THIRD_PARTY_NOTICES.md)
