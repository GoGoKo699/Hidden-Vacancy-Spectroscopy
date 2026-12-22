"""Cross-check the file scorer against both exact image tables."""
import unittest
from check_hidden_vacancies import exact_twins
from one_vacancy import exact_images
from score import score


class TestScore(unittest.TestCase):
    def test_every_image(self):
        for design, size, masses, by_base in (
            ("independent", 323, exact_twins(1), {41808: 5, 45360: 9, 18576: 11}),
            ("one-vacancy", 61, exact_images(1), {84: 1, 88: 2, 44: 2}),
        ):
            for mask, (a, b) in enumerate(masses):
                word = format(mask, "04b")[::-1]  # low bit first
                expected = by_base[a] * (1 if b > 0 else -1) if b else 0
                with self.subTest(design=design, word=word):
                    self.assertEqual(score([word + "\n"] * size, design), size * expected)

    def test_tie(self):
        self.assertEqual(score(["0110", "0111"] * 30 + ["0000"], "one-vacancy"), 0)
        self.assertEqual(score(["1000", "0100"] * 161 + ["0000"], "independent"), 0)

    def test_rejections(self):
        for batch in (["1110"] * 60, ["1110"] * 62, ["1000"] * 60 + ["0002"],
                      ["1"] * 61, [""] * 61):
            with self.assertRaises(ValueError):
                score(batch, "one-vacancy")
        with self.assertRaises(ValueError):
            score(["1111"] * 61, "independent")


if __name__ == "__main__":
    unittest.main()
