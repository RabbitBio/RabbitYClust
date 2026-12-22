# P18 distributed Set Cover

Use the existing P18 MPI command. The distributed Set Cover path automatically applies the candidate index optimization. The command line, LSH routing, sequence fetching, MPI packet layout and connected-component updates are unchanged.

## Candidate lookup

During final clustering, many seed matches can refer to the same representative. The distributed worker evaluates the length gate once per query and representative and reuses that decision when scanning seed hits.

For sufficiently long ordered posting lists, each 64-bit word records the representatives present in a block of 64 IDs. Intersecting that word with the length eligibility mask skips invalid hits. Valid hits keep their original order and anchor positions. Short, nonmonotone or oversized lists fall back to the linked representation. The index is bounded per active basin. Set Cover still applies the same alignment, scoring and selection rules.

The CPU-only pipeline retains its original candidate index. No changes to RabbitAAStore are required.

## Validation

Build with MPI and tests enabled, then run the test suite.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DYCLUST_ENABLE_MPI=ON -DYCLUST_BUILD_TESTS=ON
cmake --build build --parallel
ctest --test-dir build --output-on-failure
```

The stage 2 test compares generated candidates, their order, alignment anchors and graph edges with the original index for 32- and 64-bit IDs. MPI parity tests compare output against the CPU path with distributed parallel scans enabled.
