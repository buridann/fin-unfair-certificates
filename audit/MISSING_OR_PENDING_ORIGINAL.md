# Missing or pending artifacts

1. `c1ivlib.py` used by the old `C1/c1_local_certify.py` is not present in the Library, the old low archive, or the recovered working directory. The old driver is therefore archival-only and incomplete.
2. `c1b_admissible_verify_v4.py`, imported by historical `c1b_tail_extended.py`, was not recovered. The tail only used its `amplitude_impossible` routine; the same routine survives in `c1b_main_prefirst.py`, and the WORKING path-fixed tail points there instead.
3. The k=23 global C1c main-cover output row was not frozen as a file. The recorded session result was: processed=67505, projector exclusions=12926, amplitude exclusions=1357992 (sheet count), other exclusions=146338, delegated=14, fails=0, queue=0. This line is provenance information, not a substitute for a frozen output file.
4. Full C1c global-completeness outputs for k=25,27,29 do not exist yet. Tail outputs do exist. k=25 had an unfinished checkpointed run with no failures, but it did not reach queue=0 and the checkpoint itself was not frozen into the archive.
5. A clean theorem-aligned C1a output ledger for all odd k=7..29 was not frozen in the old archive.
