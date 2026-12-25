"""Ogham 4x5 notch matrix, epigraphic tokenizer, and formula/damage parser."""

from __future__ import annotations

from dataclasses import dataclass
import re
from typing import Dict, List, Sequence, Tuple

AICME_LETTERS: Dict[int, Tuple[str, ...]] = {
    1: ("B", "L", "F", "S", "N"),
    2: ("H", "D", "T", "C", "Q"),
    3: ("M", "G", "NG", "Z", "R"),
    4: ("A", "O", "U", "E", "I"),
}

LETTER_TO_AICME: Dict[str, int] = {}
LETTER_TO_WEIGHT: Dict[str, int] = {}
for _aicme, _letters in AICME_LETTERS.items():
    for _idx, _ch in enumerate(_letters, start=1):
        LETTER_TO_AICME[_ch] = _aicme
        LETTER_TO_WEIGHT[_ch] = _idx

VOWELS = frozenset(AICME_LETTERS[4])
CONSONANTS = frozenset(
    ch for a, ls in AICME_LETTERS.items() if a != 4 for ch in ls
)
ALL_LETTERS: Tuple[str, ...] = tuple(
    ch for a in (1, 2, 3, 4) for ch in AICME_LETTERS[a]
)

FORFEDA_DIGRAPHS = frozenset({"EA", "OI", "UI", "IA", "AE"})
FORMULA_WORDS = frozenset({"MAQI", "MAQ", "MACCI", "MUCOI", "MUCO", "KOI", "COI", "AVI"})


@dataclass(frozen=True)
class Token:
    """Single parsed Ogham character with damage/uncertainty metadata."""

    symbol: str
    in_bracket: bool
    single_bracket: bool
    word_index: int
    is_formula_word: bool
    is_final_char: bool

    @property
    def aicme(self) -> int:
        return LETTER_TO_AICME[self.symbol]

    @property
    def weight(self) -> int:
        return LETTER_TO_WEIGHT[self.symbol]

    @property
    def is_vowel(self) -> bool:
        return self.symbol in VOWELS


def _normalize_raw_chars(text: str) -> str:
    import unicodedata

    nfd = unicodedata.normalize("NFD", text)
    cleaned = "".join(ch for ch in nfd if unicodedata.category(ch) != "Mn")
    return cleaned.upper()


def _extract_letters(segment: str) -> List[str]:
    out: List[str] = []
    i = 0
    n = len(segment)
    while i < n:
        ch = segment[i]
        if ch in ("Ŋ", "Ñ"):
            out.append("NG")
            i += 1
        elif ch == "N" and i + 1 < n and segment[i + 1] == "G":
            out.append("NG")
            i += 2
        elif ch in ("V", "W"):
            out.append("F")
            i += 1
        elif ch == "K":
            out.append("C")
            i += 1
        elif ch in LETTER_TO_AICME:
            out.append(ch)
            i += 1
        else:
            i += 1
    return out


_BRACKET_RE = re.compile(r"\[([^\]]*)\]")


def parse_reading(label: str) -> List[Token]:
    """Parse an epigraphic Ogham reading into canonical tokens with bracket flags."""
    norm = _normalize_raw_chars(label)
    words = norm.split()
    raw_tokens: List[Tuple[str, bool, bool, int, bool]] = []

    for w_idx, word in enumerate(words):
        bare_letters = "".join(_extract_letters(word))
        is_formula = bare_letters in FORMULA_WORDS

        pos = 0
        for m in _BRACKET_RE.finditer(word):
            if m.start() > pos:
                for sym in _extract_letters(word[pos : m.start()]):
                    raw_tokens.append((sym, False, False, w_idx, is_formula))
            inner = m.group(1)
            if "." not in inner and "-" not in inner and "?" not in inner:
                inner_letters = _extract_letters(inner)
                is_single = len(inner_letters) == 1
                for sym in inner_letters:
                    raw_tokens.append((sym, True, is_single, w_idx, is_formula))
            pos = m.end()
        if pos < len(word):
            for sym in _extract_letters(word[pos:]):
                raw_tokens.append((sym, False, False, w_idx, is_formula))

    total = len(raw_tokens)
    return [
        Token(
            symbol=sym,
            in_bracket=in_b,
            single_bracket=single_b,
            word_index=w_idx,
            is_formula_word=is_f,
            is_final_char=(idx == total - 1),
        )
        for idx, (sym, in_b, single_b, w_idx, is_f) in enumerate(raw_tokens)
    ]


def strict_legible_runs(label: str) -> List[List[str]]:
    """Return contiguous runs of unambiguous legible Ogham letters."""
    norm = _normalize_raw_chars(label)
    broken = _BRACKET_RE.sub("|", norm)
    broken = re.sub(r"[.?/\-()<>]", "|", broken)
    broken = re.sub(r"\s+", "", broken)

    runs: List[List[str]] = []
    for chunk in broken.split("|"):
        letters = _extract_letters(chunk)
        if letters:
            runs.append(letters)
    return runs


def optimal_matrix_cost(letter_counts: Dict[str, int]) -> float:
    total = sum(letter_counts.values())
    if total == 0:
        return 0.0
    freqs = sorted((letter_counts.get(ch, 0) for ch in ALL_LETTERS), reverse=True)
    weights = [w for w in (1, 2, 3, 4, 5) for _ in range(4)]
    return sum(f * w for f, w in zip(freqs, weights)) / total


def worst_matrix_cost(letter_counts: Dict[str, int]) -> float:
    total = sum(letter_counts.values())
    if total == 0:
        return 0.0
    freqs = sorted((letter_counts.get(ch, 0) for ch in ALL_LETTERS))
    weights = [w for w in (1, 2, 3, 4, 5) for _ in range(4)]
    return sum(f * w for f, w in zip(freqs, weights)) / total
