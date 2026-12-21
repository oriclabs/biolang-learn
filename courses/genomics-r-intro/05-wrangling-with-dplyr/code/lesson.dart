// Data wrangling: the course's table of variant calls, cut down to the columns and rows a
// question needs, given new columns, counted and summed up by sample, and reshaped.
// Three E. coli samples from a long-term evolution experiment, each called against the
// ancestor's genome. One row per variant of a sample.
import 'dart:io';
import 'dart:math';

import 'package:biolang/biolang.dart';

typedef Row = Map<String, Object?>;

String words(Iterable<Object?> xs, [String sep = ' ']) => xs.join(sep);

List<Row> pick(Iterable<Row> rows, List<String> columns) => [
      for (final r in rows) {for (final c in columns) c: r[c]}
    ];

double mean(List<num> xs) => xs.reduce((a, b) => a + b) / xs.length;

num median(List<num> xs) {
  final s = [...xs]..sort();
  final half = s.length ~/ 2;
  return s.length.isOdd ? s[half] : (s[half - 1] + s[half]) / 2;
}

/// The rows in groups, by key, the groups sorted by their key as text.
List<MapEntry<Object?, List<Row>>> groups(List<Row> rows, Object? Function(Row) key) {
  final found = <Object?, List<Row>>{};
  for (final r in rows) {
    found.putIfAbsent(key(r), () => []).add(r);
  }
  return found.entries.toList()..sort((a, b) => '${a.key}'.compareTo('${b.key}'));
}

/// Writes rows as CSV: a header, then one line per row; a missing value is left empty.
void csv(String file, List<String> columns, List<Row> rows) {
  final lines = [columns.join(','), for (final r in rows) columns.map((c) => r[c] ?? '').join(',')];
  File(file).writeAsStringSync('${lines.join('\n')}\n');
}

void main() {
  final bl = BioLang.open().session();

  // Read the table.
  // BioLang reads the CSV file; Dart does the wrangling.
  final table = bl.toTable(bl.readCsv('data/combined_tidy_vcf.csv'));
  final names = table.columns;
  final variants = table.toRecords();
  print('rows ${variants.length} columns ${names.length}');
  print('columns ${words(names)}');
  num of(Row v, String c) => v[c] as num;

  // Pick columns.
  final four = ['sample_id', 'REF', 'ALT', 'DP'];
  print('four columns ${words(four)}');
  print('without CHROM ${names.where((n) => n != 'CHROM').length}');
  // dplyr's ends_with() and contains() ignore case: so does this test.
  final ends_b = names.where((n) => n.toUpperCase().endsWith('B'));
  print('ending in B ${words(ends_b)}');
  final with_i = ['POS', ...names.where((n) => n.toLowerCase().contains('i') && n != 'Indiv' && n != 'FILTER')];
  print('POS and the columns with an i ${words(with_i)}');

  // Pick rows.
  final first = variants.where((v) => v['sample_id'] == 'SRR2584863').toList();
  int count(List<Row> rows, bool Function(Row) test) => rows.where(test).length;
  print('SRR2584863 ${first.length}');
  print('REF T or G ${count(variants, (v) => ['T', 'G'].contains(v['REF']))}');
  print('indels ${count(variants, (v) => v['INDEL'] == true)}');
  print('IDV given ${count(variants, (v) => v['IDV'] != null)}');
  print('QUAL >= 100 ${count(variants, (v) => of(v, 'QUAL') >= 100)}');
  print('SRR2584863 with QUAL >= 100 ${count(first, (v) => of(v, 'QUAL') >= 100)}');
  print('SRR2584863 with MQ >= 50 or QUAL >= 100 ${count(first, (v) => of(v, 'MQ') >= 50 || of(v, 'QUAL') >= 100)}');
  print('SNPs from 1 to 2 Mb with QUAL > 200 '
      '${count(variants, (v) => of(v, 'POS') >= 1e6 && of(v, 'POS') <= 2e6 && of(v, 'QUAL') > 200 && v['INDEL'] == false)}');

  // Chain the steps with pipes.
  // Dart chains methods with dots where dplyr uses %>%.
  final SRR2584863_variants = pick(variants.where((v) => v['sample_id'] == 'SRR2584863'), ['REF', 'ALT', 'DP']);
  print('SRR2584863 rows ${SRR2584863_variants.length} columns ${words(SRR2584863_variants.first.keys)}');
  // dplyr's slice(1:6) is rows 0 to 5 here; slice(10:25) is rows 9 to 24.
  print('first six DP ${words(SRR2584863_variants.sublist(0, 6).map((v) => v['DP']))}');
  print('rows 10 to 25 DP ${words(SRR2584863_variants.sublist(9, 25).map((v) => v['DP']))}');
  final deep = pick(
      variants.where((v) => v['sample_id'] == 'SRR2584863' && of(v, 'DP') >= 10).skip(4).take(7),
      ['sample_id', 'DP', 'REF', 'ALT', 'POS']);
  print('deep rows 5 to 11 positions ${words(deep.map((v) => v['POS']))}');

  // Add a column.
  // QUAL is PHRED-scaled: the chance that the site does not vary is 10^(-QUAL/10).
  final sure = pick([for (final v in variants) {...v, 'POLPROB': 1 - pow(10, 0 - of(v, 'QUAL') / 10)}],
      ['sample_id', 'POS', 'QUAL', 'POLPROB']);
  final least = sure.reduce((low, v) => of(v, 'POLPROB') < of(low, 'POLPROB') ? v : low);
  print('columns ${words(sure.first.keys)}; least sure QUAL ${least['QUAL']} '
      'POLPROB ${of(least, 'POLPROB').toStringAsFixed(4)}');

  // Count and sum up groups.
  final per_sample = groups(variants, (v) => v['sample_id']);
  print('per sample ${words(per_sample.map((g) => '${g.key} ${g.value.length}'), ', ')}');
  final indel_counts = groups(variants, (v) => v['INDEL']);
  print('INDEL ${words(indel_counts.map((g) => '${g.key} ${g.value.length}'), ', ')}');
  final depth = [
    for (final g in per_sample)
      () {
        final dp = [for (final v in g.value) of(v, 'DP')];
        return <String, Object?>{
          'sample_id': g.key,
          'mean_DP': mean(dp),
          'median_DP': median(dp),
          'min_DP': dp.reduce(min),
          'max_DP': dp.reduce(max),
        };
      }()
  ];
  for (final s in depth) {
    print('${s['sample_id']} mean ${of(s, 'mean_DP').toStringAsFixed(2)} median ${of(s, 'median_DP').toStringAsFixed(1)} '
        'min ${s['min_DP']} max ${s['max_DP']}');
  }
  csv('depth.csv', ['sample_id', 'mean_DP', 'median_DP', 'min_DP', 'max_DP'], depth);

  // Reshape the table between long and wide.
  // A group for each sample and chromosome: the key joins the two, and each group's rows give them back.
  final long = [
    for (final g in groups(variants, (v) => '${v['sample_id']} ${v['CHROM']}'))
      {
        'sample_id': g.value.first['sample_id'],
        'CHROM': g.value.first['CHROM'],
        'mean_DP': mean([for (final v in g.value) of(v, 'DP')]),
      }
  ];
  final samples = ['SRR2584863', 'SRR2584866', 'SRR2589044'];
  final variants_wide = [
    for (final chrom in {for (final r in long) r['CHROM']})
      <String, Object?>{
        'CHROM': chrom,
        for (final s in samples)
          s: long.where((r) => r['CHROM'] == chrom && r['sample_id'] == s).firstOrNull?['mean_DP'],
      }
  ];
  print('wide ${words(variants_wide.first.keys)}');
  csv('variants_wide.csv', ['CHROM', ...samples], variants_wide);
  final back = [
    for (final w in variants_wide)
      for (final s in samples) {'CHROM': w['CHROM'], 'sample_id': s, 'mean_DP': w[s]}
  ];
  print('long again ${back.length} rows: ${words(back.map((r) => '${r['sample_id']} ${of(r, 'mean_DP').toStringAsFixed(2)}'), ', ')}');
  print('saved depth.csv variants_wide.csv');
}
