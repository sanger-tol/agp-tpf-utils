"""
Stores a set of assemblies for an organism.
"""

from __future__ import annotations

from tola.assembly.assembly import Assembly
from tola.assembly.naming_utils import ChrNamer, TaggingError, natural_key


class AssemblySetError(Exception):
    """
    Error from `AssemblySet` use.
    """


class AssemblySet(dict[str | None, Assembly]):
    """
    A `dict` to hold an `Assembly` for each haplotype in the PretextView map.
    """

    __slots__ = "chr_namer"
    chr_namer: ChrNamer

    def __init__(self, *args, **kw_args) -> None:
        super().__init__(*args, **kw_args)

    def curated(self) -> AssemblySet:
        """
        Returns a dict of all the curated assemblies
        """

        return AssemblySet((n, asm) for n, asm in self.items() if asm.curated)

    def main_assembly(self) -> tuple[str | None, Assembly]:
        """
        Returns the primary curated assembly in the set, which is either
        stored under the keys "Primary" or `None`, or is the first given by
        the list of sorted, cuated assemblies, sorted naturally, *i.e.*
        `hap1` from `["hap1", "hap2", ...]`.
        """

        curated = self.curated()
        if not curated:
            msg = (
                "Cannot choose a main Assembly from AssemblySet"
                " containing zero curated assemblies"
            )
            raise AssertionError(msg)

        for asm_key in "Primary", None:
            if asm := curated.get(asm_key):
                return asm_key, asm

        by_name = sorted(curated, key=natural_key)  # ty: ignore[no-matching-overload]
        main = by_name[0]
        return main, curated[main]


class CombinedAssemblySet(dict[tuple[str | None, str | None], Assembly]):
    """
    A `dict` to hold each `Assembly` from each species in the map combined
    into one, as required by `AssemblyStats`.  Keys are a tuple of `(species,
    haplotype)`
    """


class SpeciesAssemblySet(dict[str | None, AssemblySet]):
    """
    A `dict` to hold an `AssemblySet` for each species in the PretextView map.
    Keys are the strings "Species1", "Species2" *etc…* or `None` when only
    one species is curated and it is not tagged.
    """

    def __init__(
        self,
        *,
        species_tags: list[str] | None = None,
        chr_prefix: str | None = None,
    ) -> None:
        all_tags = [None]
        if species_tags:
            all_tags.extend(species_tags)
        super().__init__((tag, AssemblySet()) for tag in all_tags)
        for asm_set in self.values():
            asm_set.chr_namer = ChrNamer(chr_prefix=chr_prefix)

    def check_species_tagging(self) -> None:
        if self.keys() == {None}:
            return
        if self[None]:
            key_list = list(self[None])
            scaffolds = []
            for asm in self[None].values():
                for s in asm.scaffolds:
                    scaffolds.append(s)
            msg = (
                "Untagged scaffolds in Species# tagged map."
                " Are there any scaffolds without a species"
                " tag before the first with a Species# tag?"
                f"\n{key_list = }"
                f"\n{scaffolds = }"
            )
            raise TaggingError(msg)

    @property
    def main_assembly_set(self) -> AssemblySet:
        """
        Returns the "main" species `AssemblySet`, which is either the one
        tagged "Species1", or the `None` one when none are tagged.
        """
        return self.get("Species1", self[None])

    def combined_assembly_set(self) -> CombinedAssemblySet:
        """
        Returns a new `AssemblySet` with values composed of all the `Assembly`
        values found in each species' `AssemblySet`.
        """
        combined = CombinedAssemblySet()
        for species_tag, asm_set in self.items():
            for name, asm in asm_set.items():
                combined[species_tag, name] = asm
        return combined
