from __future__ import annotations

import io
import json
from collections.abc import Generator

from tola.assembly.fragment import Fragment, Junction
from tola.assembly.gap import Gap


class Scaffold:
    def __init__(
        self,
        name: str,
        rows: list[Fragment | Gap] | None = None,
        *,
        tag: str | None = None,
        haplotype: str | None = None,
        species_tag: str | None = None,
        rank: int = 0,
        original_name: str | None = None,
        original_tags: set[str] | None = None,
        location: str | None = None,
        chr_name: str | None = None,
        circular: bool = False,
        cut_part: int | None = None,
    ):
        self.name = name
        if rows:
            self.rows = [*rows]
        else:
            self.rows = []
        self.tag = tag
        self.haplotype = haplotype
        self.species_tag = species_tag
        self.rank: int = rank
        self.original_name = original_name
        self.original_tags = original_tags
        self.location = location
        self.chr_name = chr_name
        self.circular = circular
        self.cut_part = cut_part

    def clone_empty(self) -> Scaffold:
        """
        Clones a `Scaffold` or derived class, returning a base `Scaffold` with
        all of its attributes apart from `rows`.
        """
        return Scaffold(
            self.name,
            tag=self.tag,
            haplotype=self.haplotype,
            species_tag=self.species_tag,
            rank=self.rank,
            original_name=self.__original_name,
            original_tags=self.original_tags,
            location=self.location,
            chr_name=self.chr_name,
            circular=self.circular,
            cut_part=self.cut_part,
        )

    def clone_drop_end_gaps(self) -> Scaffold | None:
        """
        Clones a `Scaffold`, removing any terminal `Gap` rows.
        """
        new = self.clone_empty()
        rows = new.rows = [*self.rows]
        for end in 0, -1:
            while rows and isinstance(rows[end], Gap):
                rows.pop(end)
        return new if rows else None

    def __eq__(self, othr) -> bool:
        return self.__dict__ == othr.__dict__

    def __repr__(self) -> str:
        txt = io.StringIO()
        txt.write(f"{self.__class__.__name__}(\n    name='{self.name}',\n")
        if orig := self.__original_name:
            txt.write(f"    original_name='{orig}',\n")
        if orig_tags := self.original_tags:
            txt.write(f"    original_tags={sorted(orig_tags)!r},\n")
        if rnk := self.rank:
            txt.write(f"    rank='{rnk}',\n")
        txt.write("    rows=[\n")
        for row in self.rows:
            txt.write(f"        {row!r},\n")
        txt.write("    ],\n)")
        return txt.getvalue()

    def __str__(self) -> str:
        txt = io.StringIO()
        txt.write(f"{self.name}")
        if (orig := self.__original_name) and orig != self.name:
            txt.write(f" ({orig})")
        if orig_tags := self.original_tags:
            txt.write(f" original_tags={sorted(orig_tags)!r}")
        if rnk := self.rank:
            txt.write(f" rank={rnk}")
        txt.write("\n")
        for row in self.rows:
            txt.write(f"  {row.length:14_d}  {row}\n")
        return txt.getvalue()

    def add_row(self, row: Fragment | Gap) -> None:
        self.rows.append(row)

    @property
    def localised(self) -> bool:
        return self.location is not None

    @property
    def original_name(self) -> str:
        return self.__original_name or self.name

    @original_name.setter
    def original_name(self, name: str | None) -> None:
        self.__original_name = name

    @property
    def length(self) -> int:
        return sum(r.length for r in self.rows)

    @property
    def fragments_length(self) -> int:
        return sum(f.length for f in self.fragments())

    @property
    def gaps_length(self) -> int:
        return sum(g.length for g in self.gaps())

    @property
    def last_row_is_fragment(self) -> bool:
        if self.rows:
            return isinstance(self.rows[-1], Fragment)
        else:
            return False

    def fragments(self) -> Generator[Fragment]:
        for row in self.rows:
            if isinstance(row, Fragment):
                yield row

    def idx_fragments(self) -> Generator[tuple[int, Fragment]]:
        for i, row in enumerate(self.rows):
            if isinstance(row, Fragment):
                yield i, row

    def gaps(self) -> Generator[Gap]:
        for row in self.rows:
            if isinstance(row, Gap):
                yield row

    def idx_gaps(self) -> Generator[tuple[int, Gap]]:
        for i, row in enumerate(self.rows):
            if isinstance(row, Gap):
                yield i, row

    def fragment_tags(self) -> set[str]:
        tag_set = set()
        for frag in self.fragments():
            for t in frag.tags:
                tag_set.add(t)
        return tag_set

    def reverse(self) -> Scaffold:
        new = self.__class__(
            self.name,
            tag=self.tag,
            haplotype=self.haplotype,
            rank=self.rank,
            original_name=self.original_name,
            original_tags=self.original_tags,
        )
        new.rows = self.rows[::-1]
        for i, frag in new.idx_fragments():
            new.rows[i] = frag.reverse()
        return new

    def append_scaffold(self, othr, gap=None) -> None:
        # Add a gap if it is not the first row
        if gap and self.rows:
            self.add_row(gap)
        self.rows.extend(othr.rows)

    def fragment_junction_set(self) -> set[Junction]:
        junctions = set()
        itr = self.fragments()

        try:
            prev = next(itr)
        except StopIteration:
            return junctions

        for this in itr:
            junctions.add(prev.junction_tuple(this))
            prev = this

        return junctions

    def json_info(self) -> str:
        """
        Header information for FASTA files submitted to the ENA.

        Nuclear chromosomes:
        ```json
        {
          "chromosome_name": "2",
          "chromosome_type": "chromosome",
          "chromosome_location": "Nucleus",
          "description": "Chromosome 2",
          "molecule_type": "genomic DNA",
          "topology": "linear",
        }
        ```

        Organelle chromosomes:
        ```json
        {
          "chromosome_name": "MT",
          "chromosome_type": "chromosome",
          "chromosome_location": "Mitochondrion",
          "description": "Chromosome MT",
          "molecule_type": "genomic DNA",
          "topology": "circular",
        }
        ```

        Unplaced contigs:
        ```json
        {
          "description": "Unplaced contig SCAFFOLD_116",
          "molecule_type": "genomic DNA",
          "topology": "linear",
        }
        ```
        """
        info = {}

        if chr_name := self.chr_name:
            info["chromosome_name"] = chr_name

        if self.localised:
            info["chromosome_type"] = "chromosome"
            info["chromosome_location"] = self.location
            chr_part = f" part {n}" if (n := self.cut_part) else ""
            info["description"] = f"Chromosome {chr_name}{chr_part}"
        else:
            if chr_name:
                info["description"] = (
                    f"Chromosome {chr_name} unplaced contig {self.name}"
                )
            else:
                info["description"] = f"Unplaced contig {self.name}"

        info["molecule_type"] = "genomic DNA"
        info["topology"] = "circular" if self.circular else "linear"

        return json.dumps(info, separators=(",", ":"))
