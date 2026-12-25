"""Check the public commands against the paper's examples and a long word."""
from decimal import Decimal
from math import gcd
from pathlib import Path
import subprocess
import sys
import unittest


ROOT = Path(__file__).resolve().parents[1]


def run_counter(*args):
    return subprocess.run(
        [sys.executable, "cycles.py", *args],
        cwd=ROOT, capture_output=True, check=True, text=True,
    ).stdout


class ReproductionTests(unittest.TestCase):
    def test_saved_examples(self):
        commands = {
            "period-145": [("--weights",)],
            "critical-word": [("--word", "4")],
            "period-5455": [("--a", "402", "--b", "686", "--weights")],
            "modulo-25": [("--p", "5", "--h", "2", "--r", "2",
                           "--a", "148", "--b", "243")],
            "sharpness": [("--a", "22", "--b", "26", "--r", str(r))
                          for r in range(1, 5)],
        }
        for name, cases in commands.items():
            with self.subTest(example=name):
                actual = "".join(run_counter(*args) for args in cases)
                saved = ROOT / "examples" / (name + ".txt")
                self.assertEqual(actual, saved.read_text(encoding="utf-8"))

    def test_long_word_decimal_output(self):
        # Both N and D exceed Python's default 4,300-digit conversion limit.
        output = run_counter("--a", "22", "--b", "26", "--r", "4",
                             "--word", "1")
        _, word, *values = output.splitlines()
        self.assertEqual(len(word), 31875)
        self.assertEqual(set(word), {"0", "1"})
        # Evaluate the sum for N from the last odd step back to the first.
        numerator, power = 0, 1
        for i in reversed(range(len(word))):
            if word[i] == "1":
                numerator += power << i
                power *= 3
        difference = (1 << len(word)) - power
        expected = {"N": numerator, "D": difference,
                    "q": difference // gcd(numerator, difference)}
        self.assertEqual(len(values), len(expected))
        for line, (label, value) in zip(values, expected.items()):
            name, digits = line.split("=")
            self.assertEqual(name, label)
            self.assertTrue(digits.isdecimal())
            self.assertTrue(int(Decimal(digits)) == value, name)
