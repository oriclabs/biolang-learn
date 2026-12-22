// Manipulating and analysing data: the RNA-seq table of mouse genes, cut down to the columns
// and rows wanted, summarised by group, pivoted wide and long, and joined to gene descriptions,
// as the course's dplyr and tidyr episode does it.
// Expression of 1,474 genes in 22 samples of mouse cerebellum and spinal cord, after
// influenza infection (Blackmore and others, 2017). One row per gene and sample.
import 'dart:io';
import 'dart:math';

import 'package:biolang/biolang.dart';

typedef Row = Map<String, Object?>;
typedef Group = MapEntry<String, List<Row>>;

String words(Iterable<Object?> xs, [String sep = ' ']) => xs.join(sep);
num total(Iterable<num> xs) => xs.fold<num>(0, (a, b) => a + b);
double mean(List<num> xs) => total(xs) / xs.length;
num median(List<num> xs) {
  final s = [...xs]..sort();
  final half = s.length ~/ 2;
  return s.length.isOdd ? s[half] : (s[half - 1] + s[half]) / 2;
}

List<Row> pick(Iterable<Row> rows, List<String> columns) => [
      for (final r in rows) {for (final c in columns) c: r[c]}
    ];
List<num> expression(List<Row> rows) => [for (final r in rows) r['expression'] as num];

/// Groups sort as text, byte by byte, as dplyr's group_by() does.
List<Group> groups(Iterable<Row> rows, String Function(Row) key) {
  final found = <String, List<Row>>{};
  for (final r in rows) {
    found.putIfAbsent(key(r), () => []).add(r);
  }
  return found.entries.toList()..sort((a, b) => a.key.compareTo(b.key));
}

/// Largest first; ties keep their order (Dart's sort does not promise that, so the place breaks ties).
List<Row> largestFirst(List<Row> rows, String column) {
  final order = List.generate(rows.length, (i) => i)
    ..sort((a, b) {
      final c = (rows[b][column] as num).compareTo(rows[a][column] as num);
      return c != 0 ? c : a.compareTo(b);
    });
  return [for (final i in order) rows[i]];
}

/// pivot_wider: one row per index value, one column per name, both in order of appearance.
List<Row> wider(List<Row> rows, String namesFrom, String valuesFrom, [String index = 'gene']) {
  final names = {for (final r in rows) r[namesFrom].toString()}.toList();
  final out = <Object?, Row>{};
  for (final r in rows) {
    out.putIfAbsent(r[index], () => {index: r[index], for (final n in names) n: null})[r[namesFrom].toString()] =
        r[valuesFrom];
  }
  return out.values.toList();
}

/// pivot_longer: each row's columns in turn, row by row.
List<Row> longer(List<Row> rows, List<String> columns, String namesTo, String valuesTo) => [
      for (final r in rows)
        for (final c in columns)
          {
            for (final e in r.entries)
              if (!columns.contains(e.key)) e.key: e.value,
            namesTo: c,
            valuesTo: r[c],
          }
    ];

/// An outer join keeps every row of both tables: first the left's, then the right's that found no partner.
List<Row> outerJoin(List<Row> left, List<Row> right, String by) {
  final extra = right.first.keys.where((c) => c != by).toList();
  final rows = [
    for (final l in left)
      {...l, for (final c in extra) c: null, ...right.firstWhere((r) => r[by] == l[by], orElse: () => {})}
  ];
  final leftColumns = left.first.keys.toList();
  return [
    ...rows,
    for (final r in right)
      if (!left.any((l) => l[by] == r[by])) {for (final c in leftColumns) c: null, ...r}
  ];
}

String cellText(Object? v) {
  final s = v?.toString() ?? '';
  return s.contains(RegExp('[",\n]')) ? '"${s.replaceAll('"', '""')}"' : s;
}

/// Writes rows as CSV: a header, then one line per row; a missing value is left empty.
void csv(String file, List<String> columns, List<Row> rows) {
  final lines = [columns.join(','), for (final r in rows) columns.map((c) => cellText(r[c])).join(',')];
  File(file).writeAsStringSync('${lines.join('\n')}\n');
}

void main() {
  final bl = BioLang.open().session();

  // Read the table.
  // BioLang reads the CSV file; Dart does the rest.
  final table = bl.readCsv('data/rnaseq.csv') as BlTable;
  final names = table.columns;
  final rna = table.toRecords();
  print('rna ${rna.length} rows, ${names.length} columns');

  // Pick columns.
  print('gene, sample, tissue, expression: ${['gene', 'sample', 'tissue', 'expression'].length} columns');
  print('without tissue and organism: ${names.where((n) => n != 'tissue' && n != 'organism').length} columns');

  // Pick rows.
  print('male rows ${rna.where((r) => r['sex'] == 'Male').length}');
  print('male and not infected ${rna.where((r) => r['sex'] == 'Male' && r['infection'] == 'NonInfected').length}');
  final genes = pick(rna, ['gene', 'hsapiens_homolog_associated_gene_name']);
  final no_human = genes.where((r) => r['hsapiens_homolog_associated_gene_name'] == null).toList();
  print('no human gene named ${no_human.length}, named ${genes.length - no_human.length}');

  // Join steps with pipes.
  // Dart chains methods with dots, as R's |> and %>% do.
  final rna3 = pick(rna.where((r) => r['sex'] == 'Male'), ['gene', 'sample', 'tissue', 'expression']);
  print('rna3 ${rna3.length} rows, ${rna3.first.length} columns');
  final high = pick(
      rna.where((r) => (r['expression'] as num) > 50000 && r['sex'] == 'Female' && r['time'] == 0),
      ['gene', 'sample', 'time', 'expression', 'age']);
  print('above 50000 in females on day 0: ${high.length} rows; genes ${words({for (final r in high) r['gene']})}');

  // Make new columns.
  final hours = [
    for (final r in rna) {'time': r['time'], 'time_hours': (r['time'] as int) * 24}
  ].map((r) => {...r, 'time_mn': (r['time_hours'] as int) * 60}).toList();
  print('first row: day ${hours[0]['time']}, ${hours[0]['time_hours']} hours, ${hours[0]['time_mn']} minutes');
  final sex_genes = pick([for (final r in rna) {...r, 'expression': log(r['expression'] as num)}],
          ['gene', 'chromosome_name', 'phenotype_description', 'sample', 'expression'])
      .where((r) => r['chromosome_name'] == 'X' || r['chromosome_name'] == 'Y')
      .where((r) => r['phenotype_description'] != null)
      .where((r) => (r['expression'] as num) > 5);
  print('X or Y, described, log expression above 5: ${sex_genes.length} rows');

  // Summarise groups.
  // A key made of several columns' values groups the rows by all of them.
  final by_gene = [
    for (final g in groups(rna, (r) => '${r['gene']}')) {'gene': g.key, 'mean_expression': mean(expression(g.value))}
  ];
  print('by gene ${by_gene.length} rows; first ${by_gene[0]['gene']} ${(by_gene[0]['mean_expression'] as num).toStringAsFixed(2)}');
  final by_sample = [
    for (final g in groups(rna, (r) => '${r['sample']}')) {'sample': g.key, 'mean_expression': mean(expression(g.value))}
  ];
  print('by sample ${by_sample.length} rows; first ${by_sample[0]['sample']} ${(by_sample[0]['mean_expression'] as num).toStringAsFixed(2)}');
  final by_three = [
    for (final g in groups(rna, (r) => '${r['gene']} ${r['infection']} ${r['time']}'))
      {'group': g.key, 'mean_expression': mean(expression(g.value)), 'median_expression': median(expression(g.value))}
  ];
  print('by gene, infection and day ${by_three.length} rows; first ${by_three[0]['group']} '
      'mean ${(by_three[0]['mean_expression'] as num).toStringAsFixed(2)} median ${(by_three[0]['median_expression'] as num).toStringAsFixed(1)}');
  final dok3 = [
    for (final g in groups(rna.where((r) => r['gene'] == 'Dok3'), (r) => '${r['time']}'))
      {'time': g.value.first['time'], 'mean': mean(expression(g.value))}
  ];
  print('Dok3 by day ${words(dok3.map((d) => '${d['time']}: ${(d['mean'] as num).toStringAsFixed(1)}'), ', ')}');
  csv('dok3.csv', ['time', 'mean'], dok3);

  // Count.
  final infection = groups(rna, (r) => '${r['infection']}');
  print('by infection ${words(infection.map((g) => '${g.key} ${g.value.length}'), ', ')}');
  final counts = largestFirst([
    for (final g in groups(rna, (r) => '${r['infection']} ${r['time']}'))
      {'time': g.value.first['time'], 'infection': g.value.first['infection'], 'n': g.value.length}
  ], 'n');
  print('by infection and day ${words(counts.map((c) => '${c['infection']} ${c['time']} ${c['n']}'), ', ')}');
  csv('infection_counts.csv', ['time', 'infection', 'n'], counts);
  final per_sample = {for (final g in groups(rna, (r) => '${r['sample']}')) g.value.length};
  print('rows per sample ${words(per_sample)}');
  final seq_depth = largestFirst([
    for (final g in groups(rna, (r) => '${r['sample']}')) {'sample': g.key, 'seq_depth': total(expression(g.value))}
  ], 'seq_depth');
  print('deepest ${seq_depth[0]['sample']} ${seq_depth[0]['seq_depth']}, shallowest ${seq_depth[21]['sample']} ${seq_depth[21]['seq_depth']}');
  csv('seq_depth.csv', ['sample', 'seq_depth'], seq_depth);
  final biotypes = largestFirst([
    for (final g in groups(rna.where((r) => r['sample'] == 'GSM2545336'), (r) => '${r['gene_biotype']}'))
      {'gene_biotype': g.key, 'n': g.value.length}
  ], 'n');
  print('biotypes in GSM2545336 ${biotypes.length}; most ${biotypes[0]['gene_biotype']} ${biotypes[0]['n']}');
  csv('biotypes.csv', ['gene_biotype', 'n'], biotypes);
  final methylation = [
    for (final g in groups(rna.where((r) => r['phenotype_description'] == 'abnormal DNA methylation'), (r) => '${r['gene']} ${r['time']}'))
      {'group': g.key, 'mean_expression': mean([for (final e in expression(g.value)) log(e)])}
  ];
  print('abnormal DNA methylation genes by day ${methylation.length} rows; '
      'first ${methylation[0]['group']} ${(methylation[0]['mean_expression'] as num).toStringAsFixed(3)}');

  // Pivot wider.
  // wider() turns the samples into columns, one row per gene.
  final rna_exp = pick(rna, ['gene', 'sample', 'expression']);
  final rna_wide = wider(rna_exp, 'sample', 'expression');
  print('rna_wide ${rna_wide.length} rows, ${rna_wide.first.length} columns');
  const three_genes = ['Asl', 'Apod', 'Cyp2d22'];
  const three_samples = ['GSM2545336', 'GSM2545337', 'GSM2545338'];
  final chosen = rna_exp.where((r) => three_genes.contains(r['gene']) && three_samples.contains(r['sample'])).toList();
  // Sorted by sample; the place breaks ties, so the sort is stable.
  final order = List.generate(chosen.length, (i) => i)
    ..sort((a, b) {
      final c = (chosen[a]['sample'] as String).compareTo(chosen[b]['sample'] as String);
      return c != 0 ? c : a.compareTo(b);
    });
  final rna_with_missing_values = [
    for (final i in order)
      if (!(chosen[i]['gene'] == 'Cyp2d22' && chosen[i]['sample'] != 'GSM2545338')) chosen[i]
  ];
  print('with missing values ${rna_with_missing_values.length} rows');
  final wide_with_nil = wider(rna_with_missing_values, 'sample', 'expression');
  final missing = total([for (final s in three_samples) wide_with_nil.where((r) => r[s] == null).length]);
  print('wide ${wide_with_nil.length} rows, $missing missing');
  // values_fill = 0 in R: missing cells become 0.
  final filled = [
    for (final r in wide_with_nil) {...r, for (final s in three_samples) s: r[s] ?? 0}
  ];
  print('Cyp2d22 filled ${words(three_samples.map((s) => filled[2][s]))}');
  csv('wide_filled.csv', ['gene', ...three_samples], filled);

  // Pivot longer.
  final samples = rna_wide.first.keys.where((c) => c != 'gene').toList();
  final rna_long = longer(rna_wide, samples, 'sample', 'expression');
  print('rna_long ${rna_long.length} rows, ${rna_long.first.length} columns');
  final back = longer(wide_with_nil, three_samples, 'sample', 'expression');
  print('missing values back to long ${back.length} rows, ${back.where((r) => r['expression'] == null).length} missing');
  final rna1 = wider(pick(rna, ['gene', 'mouse', 'expression']), 'mouse', 'expression');
  final mice = rna1.first.keys.where((c) => c != 'gene').toList();
  print('rna1 ${rna1.length} rows, ${rna1.first.length} columns; long again ${longer(rna1, mice, 'mouse_id', 'counts').length} rows');
  final sex_means = [
    for (final g in groups(rna.where((r) => r['chromosome_name'] == 'Y' || r['chromosome_name'] == 'X'),
        (r) => '${r['sex']} ${r['chromosome_name']}'))
      {'sex': g.value.first['sex'], 'chromosome_name': g.value.first['chromosome_name'], 'mean': mean(expression(g.value))}
  ];
  final sex_chromosomes = pick(wider(sex_means, 'sex', 'mean', 'chromosome_name'), ['chromosome_name', 'Female', 'Male']);
  String two(Object? x) => (x as num).toStringAsFixed(2);
  print('mean on X: female ${two(sex_chromosomes[0]['Female'])} male ${two(sex_chromosomes[0]['Male'])}; '
      'on Y: female ${two(sex_chromosomes[1]['Female'])} male ${two(sex_chromosomes[1]['Male'])}');
  csv('sex_chromosomes.csv', ['chromosome_name', 'Female', 'Male'], sex_chromosomes);
  print('long again ${longer(sex_chromosomes, ['Female', 'Male'], 'gender', 'mean').length} rows');

  // Compare the times.
  final time_means = [
    for (final g in groups(rna, (r) => '${r['gene']} ${r['time']}'))
      {'gene': g.value.first['gene'], 'time': 'time${g.value.first['time']}', 'mean_exp': mean(expression(g.value))}
  ];
  final rna_time = wider(time_means, 'time', 'mean_exp');
  print('rna_time ${rna_time.length} rows, columns ${words(rna_time.first.keys)}');
  num of(Row r, String c) => r[c] as num;
  final fold = [
    for (final r in rna_time)
      {...r, 'time_8_vs_0': of(r, 'time8') / of(r, 'time0'), 'time_8_vs_4': of(r, 'time8') / of(r, 'time4')}
  ];
  print('${fold[0]['gene']}: day 8 / day 0 ${of(fold[0], 'time_8_vs_0').toStringAsFixed(3)}, '
      'day 8 / day 4 ${of(fold[0], 'time_8_vs_4').toStringAsFixed(3)}');
  final fold_long = longer(fold, ['time_8_vs_0', 'time_8_vs_4'], 'comparisons', 'Fold_changes');
  print('fold changes long ${fold_long.length} rows');
  csv('rna_time.csv', ['gene', 'time0', 'time4', 'time8', 'time_8_vs_0', 'time_8_vs_4'], fold);

  // Join tables.
  final rna_mini = rna_exp.take(10).toList();
  final annot1 = (bl.readCsv('data/annot1.csv') as BlTable).toRecords();
  final joined = outerJoin(rna_mini, annot1, 'gene');
  print('rna_mini joined to annot1 ${joined.length} rows, ${joined.first.length} columns');
  csv('joined.csv', joined.first.keys.toList(), joined);
  // annot2 names its gene column external_gene_name: rename it to join on gene.
  final annot2 = [
    for (final r in (bl.readCsv('data/annot2.csv') as BlTable).toRecords())
      {for (final e in r.entries) e.key == 'external_gene_name' ? 'gene' : e.key: e.value}
  ];
  print('joined to annot2 ${outerJoin(rna_mini, annot2, 'gene').length} rows');
  final annot3 = (bl.readCsv('data/annot3.csv') as BlTable).toRecords();
  final joined3 = outerJoin(rna_mini, annot3, 'gene');
  final no_sample = joined3.where((r) => r['sample'] == null);
  print('joined to annot3 ${joined3.length} rows; only in annot3: ${words(no_sample.map((r) => r['gene']))}');

  // Save the table.
  csv('rna_wide.csv', rna_wide.first.keys.toList(), rna_wide);
  print('saved dok3.csv infection_counts.csv seq_depth.csv biotypes.csv wide_filled.csv sex_chromosomes.csv rna_time.csv joined.csv rna_wide.csv');
}
