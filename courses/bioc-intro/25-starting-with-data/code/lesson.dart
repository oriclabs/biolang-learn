// Starting with data: an RNA-seq table of mouse genes, read and looked at, then factors,
// tables of mixed types, matrices, dates and lists, as the course's episode works through them.
// Expression of 1,474 genes in 22 samples of mouse cerebellum and spinal cord, after
// influenza infection (Blackmore and others, 2017). One row per gene and sample.
import 'dart:io';

import 'package:biolang/biolang.dart';

typedef Row = Map<String, Object?>;

String words(Iterable<Object?> xs) => xs.join(' ');

List<int> range(int from, int to) => [for (var i = from; i < to; i++) i];

num median(List<num> xs) {
  final s = [...xs]..sort();
  final half = s.length ~/ 2;
  return s.length.isOdd ? s[half] : (s[half - 1] + s[half]) / 2;
}

/// Writes rows as CSV: a header, then one line per row.
void csv(String file, List<String> columns, List<Row> rows) {
  final lines = [columns.join(','), for (final r in rows) columns.map((c) => r[c]).join(',')];
  File(file).writeAsStringSync('${lines.join('\n')}\n');
}

// lubridate's ymd() reads year-month-day text; dmy() day-month-year. A date here is a UTC DateTime.
DateTime ymd(String text) {
  final p = text.split('-').map(int.parse).toList();
  return DateTime.utc(p[0], p[1], p[2]);
}

DateTime dmy(String text) {
  final p = text.split('-').map(int.parse).toList();
  return DateTime.utc(p[2], p[1], p[0]);
}

String iso(DateTime d) => d.toIso8601String().substring(0, 10);

void main() {
  final bl = BioLang.open().session();

  // Read the table.
  // BioLang reads the CSV file; Dart holds it as a list of row maps.
  final table = bl.toTable(bl.readCsv('data/rnaseq.csv'));
  final names = table.columns;
  final rna = table.toRecords();
  print('dim ${rna.length} ${names.length}');
  print('first genes ${words(rna.take(6).map((r) => r['gene']))}');

  // Look at its columns.
  print('columns ${words(names)}');
  print('${rna.map((r) => r['gene']).toSet().length} genes, ${rna.map((r) => r['sample']).toSet().length} samples');

  // Pick rows and columns.
  // R counts rows and columns from 1, Dart from 0: R's rna[1, 6] is row 0, column 5.
  Object? cell(int r, int c) => rna[r][names[c]];
  print('[1, 1] ${cell(0, 0)}; [1, 6] ${cell(0, 5)}');
  print('first three of column 7 ${words(range(0, 3).map((r) => cell(r, 6)))}');
  final n_rows = rna.length;
  String row_text(int r) => '${cell(r, 0)} ${cell(r, 1)} ${cell(r, 2)}';
  print('row 200 ${row_text(199)}');
  print('last row ${row_text(n_rows - 1)}');
  // R's rna[n_rows / 2, ] takes row 16214: R drops the half of 16214.5.
  print('middle row ${row_text(n_rows ~/ 2 - 1)}');
  final rna_head = rna.take(6).toList();
  print('without the first column ${names.skip(1).length} columns; head ${rna_head.length} rows');
  csv('rna_head.csv', ['gene', 'sample', 'expression', 'sex', 'infection', 'time'], rna_head);

  // Make factors.
  // R's factor keeps categories with a fixed order of levels; here a list of levels does.
  final sex = ['male', 'female', 'female', 'male', 'female'];
  var levels = sex.toSet().toList()..sort();
  print('levels ${words(levels)} (${levels.length})');
  levels = ['male', 'female'];
  print('counts ${levels.map((l) => '$l ${sex.where((s) => s == l).length}').join(', ')}');
  Object? bars(List<String> values, List<String> order) => bl.layeredPlot(BlTable(['sex'], [for (final s in values) [s]]), {
        'x': 'sex', 'x_levels': order, 'theme': 'base', 'width': 504, 'height': 504,
        'xlabel': '', 'ylabel': '', 'legend': false, 'layers': [{'geom': 'bar'}],
      });
  bl.saveSvg(bars(sex, levels), 'sex.svg');
  // New names for the levels: male becomes M, female F.
  final renamed = [for (final s in sex) s == 'male' ? 'M' : 'F'];
  print('renamed ${words(renamed)}');
  bl.saveSvg(bars(renamed, ['M', 'F']), 'sex_mf.svg');

  // Mix types in a table.
  // BioLang's typeof() names each value's type once it is in BioLang.
  final country_climate = <String, List<Object>>{
    'country': ['Canada', 'Panama', 'South Africa', 'Australia'],
    'climate': ['cold', 'hot', 'temperate', 'hot/temperate'],
    'temperature': ['10', '30', '18', '15'],
    'northern_hemisphere': ['TRUE', 'TRUE', 'FALSE', 'FALSE'],
    'has_kangaroo': [0, 0, 0, 1],
  };
  print('country_climate ${country_climate['country']!.length} rows; '
      'temperature is ${bl.typeof(country_climate['temperature']![0])}, '
      'has_kangaroo is ${bl.typeof(country_climate['has_kangaroo']![0])}');

  // Make a matrix.
  // R fills matrix(1:9, ncol = 3) column by column: 1, 2, 3 go down the first column.
  final m = [for (final r in range(0, 3)) [for (final c in range(0, 3)) 1 + r + 3 * c]];
  print('matrix rows ${m.map(words).join(' / ')}');
  bl.setSeed(123);
  final draws = bl.rnorm(3000);
  final big = [for (final r in range(0, 1000)) [for (final c in range(0, 3)) draws[r + 1000 * c]]];
  print('random matrix ${big.length} ${big[0].length}');

  // Work with dates.
  print('my_date ${iso(ymd('2015-01-01'))}');
  const columns = [
    [1996, 2, 24, 4], [1992, 3, 8, 5], [1987, 3, 1, 1], [1986, 10, 5, 9], [2000, 1, 8, 3],
    [1990, 8, 17, 8], [2002, 3, 13, 10], [1994, 4, 10, 2], [1997, 5, 11, 6], [1985, 5, 24, 7],
  ];
  final x = [for (final v in columns) <String, Object?>{'year': v[0], 'month': v[1], 'day': v[2], 'value': v[3]}];
  final pasted = [for (final r in x) '${r['year']}-${r['month']}-${r['day']}'];
  print('pasted ${words(pasted)}');
  for (final r in x) {
    r['date'] = iso(ymd('${r['year']}-${r['month']}-${r['day']}'));
  }
  print('dates ${words(x.map((r) => r['date']))}');
  final sorted_dates = [for (final r in x) r['date'] as String]..sort();
  // The median date lies halfway between the 5th and 6th: count the days from the earliest.
  final earliest = ymd(sorted_dates[0]);
  final days = [for (final d in sorted_dates) ymd(d).difference(earliest).inDays];
  final middle = iso(earliest.add(Duration(days: median(days).floor())));
  print('earliest ${sorted_dates[0]} median $middle latest ${sorted_dates[9]}');
  final from_dmy = [for (final r in x) iso(dmy('${r['day']}-${r['month']}-${r['year']}'))];
  print('day first gives the same ${range(0, x.length).every((i) => from_dmy[i] == x[i]['date'])}');
  csv('dates.csv', ['year', 'month', 'day', 'value', 'date'], x);

  // Keep different things in a list.
  // A list can hold values of any kind: numbers, letters, a table and another list.
  final letters = [for (final i in range(0, 26)) String.fromCharCode(97 + i)];
  final l = <List<Object?>>[range(1, 11), letters, x, [1, 2, 3]];
  print('list of ${l.length}; first ${words(l[0])}; letters ${l[1].length}; table rows ${l[2].length}');

  // Save the table.
  csv('my_rna.csv', ['gene', 'sample', 'expression'], rna.take(6).toList());
  print('saved rna_head.csv dates.csv my_rna.csv sex.svg sex_mf.svg');
}
