# L research and verification package

> Status: unrefereed research material produced with AI assistance (OpenAI Codex and Anthropic Claude); not reviewed by an independent human expert. 심사 전 자료이며 AI 도구로 작성·검증했고 사람 전문가 검토는 아직 없다.

The Korean report gives the mathematical claims and their evidence levels. Start with [REPORT.md](REPORT.md). The full-cube SK computation concerns the middle-overlap endpoint tree. The spherical calculations concern energy and the separate quadratic and pure-field marks at positive depth.

Run all independent suites from this directory with assertions enabled.

~~~sh
python3 -B verify_all.py
~~~

Use an environment providing [the Python dependencies](requirements.txt), a C++17/20 compiler accessible as clang++ and c++, and IEEE-754 binary64 arithmetic with gradual underflow. The run writes temporary copies and transcripts under build/. The data used to reconstruct the reference tree are included. Replaying the independent tests does not need Arb or access to the original source repository. A separately documented, optional historical exporter in sk/ can regenerate the reference split topology from the old pinned software when K is present. The old Python and Arb functions are not imported by the independent verification path. The exact table of original run times and the independent audit snapshots are included in the individual suites. The aggregate replay timings are a separate end-to-end measurement.

The figure is supplied in general/parameter-map.png. To regenerate it, install Matplotlib and run general/plot.py in Python. The Markdown notes link to the earlier mathematical manuscript in the sibling K directory as a reference; the executable tests use the bundled raw inputs. [Input hashes](sk/inputs/SHA256SUMS) · [Proof for the general contact test](general/PROOF.md) · [Fixed-spectrum obstruction](weighted-witness/ARGUMENT.md)
