# External UMI grouping validation

The compatibility workflow compares the public `kira-umi` alignment CLI
with UMI-tools 1.1.6 and fgbio 4.1.1. Use the pinned versions and set
`PYTHONHASHSEED=0` for the UMI-tools oracle. Run the Python regression
suite without external dependencies.

```sh
python3 -B -m unittest discover -s scripts -p 'test_differential.py'
PYTHONHASHSEED=0 python3 scripts/differential_umi_tools.py target/debug/kira-umi
python3 scripts/differential_fgbio.py target/debug/kira-umi /path/to/fgbio-4.1.1.jar
```

The compatibility job installs setuptools 81.0.0 before building UMI-tools
without build isolation. The [1.1.6 bootstrap](https://github.com/CGATOxford/UMI-tools/blob/v1.1.6/ez_setup.py)
imports distutils and pkg_resources. The latter was
[removed in setuptools 82](https://setuptools.pypa.io/en/latest/deprecated/pkg_resources.html).
This constraint applies only to the Python reference environment.

## Comparison units

Every alignment has a fixture-assigned identity based on QNAME and the
first/last segment flag bits. The comparator verifies the full inventory
before comparing canonical family membership and molecule counts. It
allows arbitrary family ID renaming and output order. It also checks
which records have no MI, including percentile-filtered reads. A
dropped alignment with an otherwise present UMI, a repeated alignment,
and a missing mate all fail the inventory comparison.

The UMI-tools oracle calls `UMIClusterer` for the accumulated UMI support
from the same fixture in lexical UMI order, then expands each reference
cluster back to individual read names. Runs cover five methods, two Hamming radii,
17 support distributions and two input orders. The fixtures include
connected UMI chains, equal support, severe abundance skew, and 12- to
18-base UMIs. This exercises the clustering API. See the [compatibility
contract](COMPATIBILITY.md) for differences between command pipelines.

The fgbio oracle runs `GroupReadsByUmi` with an explicit mapping-quality
threshold. Three fixed-length strategies test multiple loci and a
12-base skewed group in both original and shuffled order. The paired
strategy tests mate-ordered 10-base UMI segments, a lower-support
one-substitution neighbor, complementary template orientations,
and family separation when an endpoint changes. The oracle checks
strand membership within each molecule while preserving the `/A`
and `/B` labels.

Representative comparisons exercise two cases with fixed MAPQ and unique
quality maxima. A strong winner in the lead UMI produces the same
representative in both tools. A stronger read from a lower-support UMI
exposes a deliberate policy difference. For that fixture, fgbio selects
the highest-quality read across the family and kira-umi selects the
highest-quality read carrying the lead UMI.

All fixtures are synthetic. The comparisons cover read membership,
molecule counts, orientation and representative selection within the
fixture contracts.
