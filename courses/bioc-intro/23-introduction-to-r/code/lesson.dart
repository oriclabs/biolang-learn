// Introduction to R, in Dart with BioLang: values, names, functions, vectors, missing
// values, sequences and random numbers, as the course's episode works through them.
// No data file: every value is typed in or drawn at random, as the course does.
import 'dart:math';

import 'package:biolang/biolang.dart';

String words(Iterable<Object?> xs) => xs.join(' ');

double mean(List<num> xs) => xs.fold<num>(0, (a, b) => a + b) / xs.length;

double sd(List<num> xs) {
  final m = mean(xs);
  return sqrt(xs.fold<num>(0, (a, x) => a + (x - m) * (x - m)) / (xs.length - 1));
}

num median(List<num> xs) {
  final s = [...xs]..sort();
  final half = s.length ~/ 2;
  return s.length.isOdd ? s[half] : (s[half - 1] + s[half]) / 2;
}

List<int> range(int from, int to, [int by = 1]) => [for (var i = from; i < to; i += by) i];

List<T> repeat<T>(List<T> xs, int times) => [for (var t = 0; t < times; t++) ...xs];

bool same(List<Object?> a, List<Object?> b) =>
    a.length == b.length && [for (var i = 0; i < a.length; i++) a[i] == b[i]].every((x) => x);

void main() {
  final bl = BioLang.open().session();

  // Do arithmetic.
  print('3 + 5 = ${3 + 5}');
  print('12 / 7 = ${(12 / 7).toStringAsFixed(6)}');

  // Create objects.
  num weight_kg = 55;
  print('weight_kg $weight_kg, in pounds ${(2.2 * weight_kg).toStringAsFixed(1)}');
  weight_kg = 57.5;
  final weight_lb = 2.2 * weight_kg;
  print('weight_kg ${weight_kg.toStringAsFixed(1)}, weight_lb ${weight_lb.toStringAsFixed(1)}');
  // The course's quiz: which values do mass and age end with?
  var mass = 47.5;
  var age = 122;
  mass = mass * 2.0;
  age = age - 20;
  final mass_index = mass / age;
  print('mass ${mass.toStringAsFixed(1)} age $age mass_index ${mass_index.toStringAsFixed(6)}');

  // Call functions.
  print('round(3.14159) ${3.14159.round()}');
  print('round(3.14159, 2) ${(3.14159 * 100).round() / 100}');

  // Make vectors.
  var weight_g = [50, 60, 65, 82];
  var molecules = ['dna', 'rna', 'protein'];
  print('weight_g ${words(weight_g)} (${weight_g.length} values)');
  print('molecules ${words(molecules)} (${molecules.length} values)');
  weight_g = [30, ...weight_g, 90];
  print('weight_g ${words(weight_g)}');

  // See how types mix.
  // R turns a vector of mixed values into one type; a Dart list keeps each value's own.
  // BioLang's typeof() names each value's type once it is in BioLang.
  final num_char = <Object>[1, 2, 3, 'a'];
  final num_logical = <Object>[1, 2, 3, true, false];
  final char_logical = <Object>['a', 'b', 'c', true];
  final tricky = <Object>[1, 2, 3, '4'];
  final mixed = {'num_char': num_char, 'num_logical': num_logical, 'char_logical': char_logical, 'tricky': tricky};
  for (final pair in mixed.entries) {
    print('${pair.key} types ${words(pair.value.map(bl.typeof))}');
  }

  // Pick values.
  // Dart counts from 0: R's molecules[2] is molecules[1] here.
  molecules = ['dna', 'rna', 'peptide', 'protein'];
  print('second ${molecules[1]}; third and second ${words([2, 1].map((i) => molecules[i]))}');
  print('more ${words([0, 1, 2, 1, 0, 3].map((i) => molecules[i]))}');
  List<String> without(List<int> drop) => [for (var i = 0; i < molecules.length; i++) if (!drop.contains(i)) molecules[i]];
  print('all but the first ${words(without([0]))}; all but the 1st and 3rd ${words(without([0, 2]))}');
  weight_g = [21, 34, 39, 54, 55];
  final keep = [true, false, true, true, false];
  print('by a mask ${words([for (var i = 0; i < 5; i++) if (keep[i]) weight_g[i]])}');
  print('tests ${words(weight_g.map((w) => w > 50))}');
  print('above 50 ${words(weight_g.where((w) => w > 50))}');
  print('below 30 or above 50 ${words(weight_g.where((w) => w < 30 || w > 50))}');
  print('at least 30 and 21 ${weight_g.where((w) => w >= 30 && w == 21).length} values');
  molecules = ['dna', 'rna', 'protein', 'peptide'];
  final wanted = ['rna', 'dna', 'metabolite', 'peptide', 'glycerol'];
  print('rna or dna ${words(molecules.where((m) => m == 'rna' || m == 'dna'))}');
  print('in the list ${words(molecules.map(wanted.contains))}');
  print('those ${words(molecules.where(wanted.contains))}');

  // Compare text.
  // Text is compared letter by letter: "four" comes after "five" as "o" comes after "i".
  print('"four" > "five" ${'four'.compareTo('five') > 0}');

  // Name the values.
  // R's named vector is a Dart map: each value is reached by its name.
  final x = {'A': 1, 'B': 5, 'C': 3, 'D': 5, 'E': 10};
  print('names ${words(x.keys)}');
  print('A and C ${x['A']} ${x['C']}');

  // Handle missing values.
  // null is Dart's missing value: leave it out before computing, as na.rm = TRUE does.
  List<int?> heights = [2, 4, 4, null, 6];
  final present = heights.whereType<int>().toList();
  print('mean ${mean(present).toStringAsFixed(1)} max ${present.reduce(max)} without the missing value');
  heights = [63, 69, 60, 65, null, 68, 61, 70, 61, 59, 64, 69, 63, 63, null, 72, 65, 64, 70, 63, 65];
  final heights_no_na = heights.whereType<int>().toList();
  print('${heights_no_na.length} heights, median ${median(heights_no_na).toStringAsFixed(1)}, '
      'above 67: ${heights_no_na.where((h) => h > 67).length}');

  // Make sequences.
  print('three zeros ${words(repeat([0], 3))}; two false ${words(repeat([false], 2))}');
  print('rep(-1, 5) ${words(repeat([-1], 5))}');
  print('rep(c(1, 2, 3), 5) ${words(repeat([1, 2, 3], 5))}');
  print('each 5 times ${words([1, 2, 3].expand((v) => repeat([v], 5)))}');
  print('seq(1, 20, by = 2) ${words(range(1, 21, 2))}');
  print('1:5 ${words(range(1, 6))}');
  // R's seq(1, 20, length.out = 3): three numbers spaced evenly from 1 to 20.
  print('three from 1 to 20 ${words(range(0, 3).map((i) => (1 + i * (20 - 1) / 2).toStringAsFixed(1)))}');

  // Draw random numbers.
  // A seed makes the draws the same every run. BioLang's generator is not R's: the numbers
  // differ from the course's, but every language here gets BioLang's.
  bl.setSeed(123);
  final first = bl.sample(range(1, 11), 10) as List<Object?>;
  bl.setSeed(123);
  final again = bl.sample(range(1, 11), 10) as List<Object?>;
  final sorted = first.cast<int>().toList()..sort();
  print('the same seed, the same order: ${same(first, again)}; all of 1 to 10: ${same(sorted, range(1, 11))}');
  bl.setSeed(1);
  final with_replacement = [for (var i = 0; i < 10; i++) bl.randomInt(1, 5)];
  print('ten draws from 1 to 5, all in range: ${with_replacement.every((v) => v >= 1 && v <= 5)}');
  bl.setSeed(1);
  final n01 = bl.rnorm(1000).cast<num>();
  final n100 = bl.rnorm(1000, 100, 5).cast<num>();
  print('N(0, 1) mean ${mean(n01).toStringAsFixed(2)} sd ${sd(n01).toStringAsFixed(2)}; '
      'N(100, 5) mean ${mean(n100).toStringAsFixed(1)} sd ${sd(n100).toStringAsFixed(1)}');
  bl.saveSvg(bl.density(n01, {'title': '', 'xlab': 'N(0, 1)', 'theme': 'base'}), 'normal_0_1.svg');
  bl.saveSvg(bl.density(n100, {'title': '', 'xlab': 'N(100, 5)', 'theme': 'base'}), 'normal_100_5.svg');
  print('saved normal_0_1.svg normal_100_5.svg');
}
