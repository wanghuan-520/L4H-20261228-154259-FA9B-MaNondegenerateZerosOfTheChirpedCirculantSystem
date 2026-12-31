# arXiv follow-up for FA9B

The previous query had failed at the TLS connection. On 2026-12-31 all six rerun queries to the arXiv Atom API returned valid search responses. Each used `start=0` and requested 50 results. The advertised total equaled the returned count for each query.

| Saved query response | Query | Results |
| --- | --- | ---: |
| `arxiv-all.xml` | `all:"chirped circulant"` | 0 |
| `arxiv-ti.xml` | `ti:"Orthogonal bases of symmetric unitary matrices"` | 0 |
| `arxiv-author.xml` | `au:"Qiyuan Ma" AND (all:"unitary" OR all:"Werner")` | 0 |
| `arxiv-basis.xml` | `ti:"symmetric unitary" AND submittedDate:[202611150000 TO 202701010000]` | 0 |
| `arxiv-circulant.xml` | `ti:circulant AND (all:"Werner Holevo" OR all:"orthogonal bases")` | 0 |
| `arxiv-werner.xml` | `all:"Werner Holevo" AND submittedDate:[202611150000 TO 202701010000]` | 1 |

The single returned paper, by Sujeet Bhalerao, Mayank Bhatia and Felix Leditzky, studies output norms, entropies and capacities of orthogonally covariant channels, including the generalized Werner–Holevo family. Its abstract and sections 3.1.2 and 4.2 distinguish its objectives from the consecutive-chirp zero question. A full-text search yielded no chirp or mixed-unitary-rank discussion. I did not find an earlier arXiv certificate for the frozen equations at 69 or 71 in this search. The earlier audit includes Zenodo and GitHub evidence for related basis results. [Bhalerao–Bhatia–Leditzky v1](https://arxiv.org/pdf/2612.25015v1) · [Prior audit](../README.md)
