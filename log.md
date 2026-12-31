# Research log

31 December 2026, UTC+8. Times are approximate. This is a summary of the research process.

* 19:35–19:36. Searched the Physics Commons catalog and checked recent GitHub issues. Several other candidates already had full solutions. Read Xiaotian Li's PC-91589 proposal and the two optimization problems, including the direction of the immediate inequality.
* 19:36–19:37. Derived the upper dual from its five multipliers. Compared it with the shortening construction of Song, Zong and Yang, arXiv:2611.12993v3. The reduction preserves the first dual variable. With the last slack set to zero the proof would require positivity of twice the identity minus C, which fails in the difficult case.
* 19:37–19:38. Inspected the original verifier, matrix inputs and Gram data at revision 482e41dfb6a325f00da84b2880bcff8eaf3f37dc. Tested the cost of shifting the problematic input by an upper bound on its negative part. An initial numerical scan suggested all regions had enough margin, with middle region 50 the tightest. These floating-point estimates are not used in the proof.
* 19:38–19:39. Wrote a standard-library verifier using ordered complex matrix units and the residual in each output row separately. It reconstructs the shifted inequality from the three original data files. Checked the tree coverage, dyadic intervals, upper cube and strict rational bounds. Parallel local reviews checked the upper dual and the assumptions of Lemma 3.
* 19:39–19:41. Compared against a second check using the original authors' coefficient reconstruction with the cost of the new shift subtracted afterwards. That independent calculation used a coarser global bound and gave a minimum above 0.000029. The direct row calculation gives a minimum above 0.000030. Both identify middle certificate 50. Rechecked transpose conventions, signs and normalization against the written argument. Prepared the proof, reproduction instructions and fixed-input replay.

The work uses the original authors' certificates. The claim of equality still requires external review.
