# Second scan for real mistakes, all diseases: result (2026-12-31)

**12 new public series from 12 labs have names on the wrong rows, and the labs' own raw files confirm it.** 9 of them belong to a published paper. Together with the 3 series of the first scan, which were all found again, this makes 15. These mistakes are real, not made by us. Rules: `rowfix_scan2_rules_2026-12-31.md`, written before the run. Numbers: `output/rowfix_scan2_2026-12-31.json`. Series numbers and labs are private until the labs are told.

## What was looked at
13,239 entries of seven chips, 12,731 could be read, 11,609 had levels that can be checked. 926 did not fit and got a second look in the lab's own row order.

## Leads (each study counted once, the 3 known series left out)
| Group | Series | Labs | With a paper |
|---|---|---|---|
| **Confirmed: raw file fits the rowfix names (0.9 or more) and not the published names (under 0.5)** | **12** | **12** | **9** |
| The raw file fits the rowfix names much better, but at 0.81 to 0.87, so the limit of 0.9 was missed | 4 | 3 | 4 |
| The raw file has the same names as the published table, so it cannot tell | 3 | 3 | 3 |
| Names fit neither way, not repaired | 1 | 1 | 0 |
| Shifted stretches seen, but no raw table that we can read here | 12 | 12 | 8 |
| No level fit at all, and no shift found (can be ratios or other material, **not** counted as mistakes) | 88 | | 76 |

In 6 of the 12 series without a readable raw table, rowfix gives more than 90% of the rows another name. They have raw chip files, but reading them needs the chip layout files, which this machine could not reach.

In the 4 series that missed the limit, rows that kept their names fit the raw file as badly as rows that were renamed (0.82 to 0.85 against 0.81 to 0.87). So the lower fit comes from the way the lab processed the data. This was looked at after the result, so they stay out of the count.

## How well were the real mistakes repaired?
The true name of each row was taken from the raw file (nearest row in up to 6 samples). rowfix never saw the raw file. 9 of the 12 tables could be scored, 368,412 rows. Mean over tables:

| Method (same correct tables) | Right | Wrong | Lowest right | Highest wrong |
|---|---|---|---|---|
| **rowfix, several labs** | **99.4%** | **0.01%** | 95.8% | 0.03% |
| rowfix, one lab | 99.1% | 0.01% | 94.9% | 0.03% |
| Window by window | 98.8% | 0.9% | 94.5% | 4.7% |
| One shift for the whole table | 57.2% | 42.8% | 22.4% | 77.6% |
| MuFu, our copy | 23.1% | 35.8% | 0.0% | 76.1% |
| The published names | 16.4% | 83.6% | 0.0% | 100.0% |

- **Window by window is almost as good at naming these tables.** The gain of rowfix is fewer wrong names (0.01% against 0.9%), not many more right ones. Most real mistakes here are simple: lost rows, so that the names slip by a few rows.
- The other 3 confirmed tables are harder. One has a single usable sample, one was processed in a way that gives too few sure rows, and in one rowfix named only 16.5% of the rows and refused the rest. In the confirmed tables rowfix named 16.5% to 100% of the rows.

## Weak points
- **The scan only finds mistakes that a shift in a known name order explains.** So the repair looks better here than it would on all mistakes. The count is a lower limit for the same reason.
- This is not one of the locked tests of rowfix. The rules for counting were fixed first, but the scoring by row and the rivals were added after the first finds.
- rowfix names were used to see which raw column belongs to which sample. The true names themselves come from the raw values only.
- In one confirmed series some samples still fit the raw file badly after the repair (0.18 to 0.90), so samples may have different mistakes.
- 11 of the 12 confirmed series are from one chip (GPL10558), for which labs put the raw tables on the server. We cannot say that other chips have fewer mistakes.
- We do not know if the papers used the wrong tables. The mistake may have happened only when the table was sent to the public server.
- "12 labs" means 12 contact persons.
- No lab has confirmed a mistake yet.

Code: `src/rowfix_scan2.py`, `rowfix_scan2_check.py`, `rowfix_scan2_real.py`, `rowfix_scan2_count.py`.
