// Factors and data frames: the course's table of variant calls, read, summed up, cut into
// pieces and sorted, and the spreadsheet that describes the samples.
// Three E. coli samples from a long-term evolution experiment, each called against the
// ancestor's genome. One row per variant of a sample.
import 'dart:io';
import 'dart:math';

import 'package:biolang/biolang.dart';

typedef Row = Map<String, Object?>;

String words(Iterable<Object?> xs) => xs.join(' ');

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

void main() {
  final bl = BioLang.open().session();

  // Read the table of variant calls.
  final table = bl.toTable(bl.readCsv('data/combined_tidy_vcf.csv'));
  final names = table.columns;
  final variants = table.toRecords();
  print('dim ${variants.length} ${names.length}');
  // R's summary() gives each column's smallest, middle, mean and largest value.
  for (final col in ['POS', 'QUAL', 'DP']) {
    final s = [for (final v in variants) v[col] as num];
    final mean = s.reduce((a, b) => a + b) / s.length;
    print('$col min ${s.reduce(min).toStringAsFixed(3)} median ${median(s).toStringAsFixed(3)} '
        'mean ${mean.toStringAsFixed(3)} max ${s.reduce(max).toStringAsFixed(3)}');
  }

  // Keep four columns.
  // R's variants[, c(1:3, 6)] keeps the 1st to 3rd and the 6th column.
  final kept = [for (final i in [0, 1, 2, 5]) names[i]];
  final subset = [for (final v in variants) {for (final c in kept) c: v[c]}];
  print('subset ${words(kept)}');
  final alt_alleles = [for (final v in subset) v['ALT']];
  print('first ALT ${words(alt_alleles.take(6))}');

  // Count the bases the SNPs change to.
  // R makes the one-letter ALTs a factor: its levels are the bases, in alphabetical order.
  final snps = [for (final b in ['A', 'T', 'G', 'C']) ...alt_alleles.where((a) => a == b).cast<String>()];
  final levels = snps.toSet().toList()..sort();
  final counts = [for (final b in levels) snps.where((s) => s == b).length];
  print('levels ${words(levels)} counts ${words(counts)}');
  // plot() of a factor draws one bar for each level.
  Object? bars(List<String> order) => bl.layeredPlot(BlTable(['ALT'], [for (final s in snps) [s]]), {
        'x': 'ALT', 'x_levels': order, 'theme': 'base', 'width': 504, 'height': 504,
        'xlabel': '', 'ylabel': '', 'legend': false, 'layers': [{'geom': 'bar'}],
      });
  bl.saveSvg(bars(levels), 'snps.svg');
  // Levels in the order of their counts, from the rarest base to the commonest.
  final order = List.generate(levels.length, (i) => i)..sort((a, b) => counts[a].compareTo(counts[b]));
  final ordered = [for (final i in order) levels[i]];
  bl.saveSvg(bars(ordered), 'snps_ordered.svg');
  print('ordered levels ${words(ordered)}');

  // Pick values by row and column.
  // R counts rows and columns from 1, Dart from 0: R's variants[2, 4] is row 1, column 3.
  Object? cell(int r, int c) => variants[r][names[c]];
  print('[1, 1] ${cell(0, 0)}');
  print('[2, 4] ${cell(1, 3) ?? 'NA'}');
  print('[801, 29] ${cell(800, 28)}');
  print('first four sample_id ${words(variants.take(4).map((v) => v['sample_id']))}');
  final ten = [for (final v in variants.take(10)) {'REF': v['REF'], 'ALT': v['ALT']}];
  print('first ten REF>ALT ${words(ten.map((v) => '${v['REF']}>${v['ALT']}'))}');
  final ref_a = variants.where((v) => v['REF'] == 'A').toList();
  print('REF A rows ${ref_a.length}, first positions ${words(ref_a.take(6).map((v) => v['POS']))}');
  final SRR2584863_variants = variants.where((v) => v['sample_id'] == 'SRR2584863').toList();
  print('SRR2584863 dim ${SRR2584863_variants.length} ${names.length}');

  // Change a value's type.
  // A list of text stays text until it is turned into numbers; "X" is not a number.
  final snp_chromosomes_2 = ['3', '11', 'X', '6'];
  final as_numbers = [for (final c in snp_chromosomes_2) double.tryParse(c)];
  print('as numbers ${words(as_numbers.map((x) => x == null ? 'NA' : x.toInt()))}');
  final snp_positions_2 = [for (final p in ['8762685', '66560624', '67545785', '154039662']) int.parse(p)];
  print('positions as numbers ${words(snp_positions_2)}');
  // R's as.numeric() of a factor gives each value's level number, counted from 1.
  final codes = [for (final s in snps) levels.indexOf(s) + 1];
  print('level numbers ${words(codes.take(6))}');

  // Sort the rows.
  num dp(Row v) => v['DP'] as num;
  print('max DP ${variants.map(dp).reduce(max)}');
  final rising = [...variants]..sort((a, b) => dp(a).compareTo(dp(b)));
  print('lowest DP ${words(rising.take(6).map(dp))}');
  final falling = [...variants]..sort((a, b) => dp(b).compareTo(dp(a)));
  print('highest DP ${words(falling.take(6).map(dp))}');

  // Rename a column and save.
  final renamed = [for (final c in names) c == 'sample_id' ? 'strain' : c];
  print('first columns ${words(renamed.take(3))}');
  csv('SRR2584863_variants.csv', ['POS', 'sample_id', 'REF', 'ALT', 'DP'], SRR2584863_variants);

  // Read the samples' spreadsheet.
  // BioLang reads the workbook, so Dart needs no Excel reader of its own.
  final workbook = bl.readExcel('data/Ecoli_metadata.xlsx');
  final meta_names = workbook.columns;
  final Ecoli_metadata = workbook.toRecords();
  print('metadata dim ${Ecoli_metadata.length} ${meta_names.length}');
  final cit = Ecoli_metadata.map((m) => m['cit'] as String).toSet().toList()..sort();
  print('cit levels ${words(cit)} counts ${words(cit.map((c) => Ecoli_metadata.where((m) => m['cit'] == c).length))}');
  print('[7, 7] ${Ecoli_metadata[6][meta_names[6]]}');
  print('median genome_size ${median([for (final m in Ecoli_metadata) m['genome_size'] as num])}');
  final solution = [
    for (final m in Ecoli_metadata)
      {
        'sample_id': m['sample'],
        'generation': m['generation'],
        'cit': m['cit'],
        'genome_size_bp': ((m['genome_size'] as num) * 1000000).round(),
      }
  ];
  csv('exercise_solution.csv', ['sample_id', 'generation', 'cit', 'genome_size_bp'], solution);
  print('saved SRR2584863_variants.csv exercise_solution.csv snps.svg snps_ordered.svg');
}

