// Importing and annotating the data: read counts of mouse cerebellum, the samples and the
// genes read from three files, checked against each other and kept together, as the course
// builds its SummarizedExperiment; then genes kept by type and looked up by their Entrez ID.
// Study GSE96870 (Blackmore and others, 2017): 22 samples, female and male mice, before and
// 4 and 8 days after influenza infection.
import 'dart:io';
import 'dart:math';

import 'package:biolang/biolang.dart';

typedef Row = Map<String, Object?>;

String words(Iterable<Object?> xs, [String sep = ' ']) => xs.join(sep);
double mean(List<num> xs) => xs.fold<num>(0, (a, b) => a + b) / xs.length;
double median(List<num> xs) {
  final s = [...xs]..sort();
  final half = s.length ~/ 2;
  return (s.length.isOdd ? s[half] : (s[half - 1] + s[half]) / 2).toDouble();
}

// R's quantile, type 7.
double quantile(List<num> xs, double p) {
  final s = [...xs]..sort();
  final h = (s.length - 1) * p;
  final lo = h.floor();
  return (s[lo] + (h - lo) * (s[min(lo + 1, s.length - 1)] - s[lo])).toDouble();
}

bool sameList(List<Object?> a, List<Object?> b) =>
    a.length == b.length && [for (var i = 0; i < a.length; i++) a[i] == b[i]].every((x) => x);

// Text in byte order, as BioLang sorts it.
int bytes(String a, String b) => a.compareTo(b);

String cellText(Object? v) {
  final s = v?.toString() ?? '';
  return s.contains(RegExp('[",\n]')) ? '"${s.replaceAll('"', '""')}"' : s;
}

void csv(String file, List<String> columns, List<Row> rows) => File(file).writeAsStringSync([
      columns.map(cellText).join(','),
      for (final r in rows) columns.map((c) => cellText(r[c])).join(','),
    ].map((line) => '$line\n').join());

List<String> geneNames(List<Row> rows) => [for (final r in rows) r['gene'] as String];

// Like SummarizedExperiment(), refuse parts that do not belong together.
typedef Se = ({List<Row> assay, List<String> assayColumns, List<Row> rowData, List<Row> colData});

Se makeSe(List<Row> assay, List<String> assayColumns, List<Row> rowData, List<Row> colData) {
  final samples = assayColumns.where((c) => c != 'gene').toList();
  if (!sameList(samples, [for (final s in colData) s['sample']])) {
    throw StateError(
        'the samples of the counts (${samples.length}) are not the samples of colData (${colData.length})');
  }
  if (!sameList(geneNames(assay), geneNames(rowData))) {
    throw StateError('the genes of the counts are not the genes of rowRanges, in order');
  }
  return (assay: assay, assayColumns: assayColumns, rowData: rowData, colData: colData);
}

void main() {
  final bl = BioLang.open().session();

  // Read the counts.
  // One row per gene, one column per sample. BioLang reads the files; Dart holds them.
  final countsTable = bl.toTable(bl.readCsv('data/GSE96870_counts_cerebellum.csv'));
  final counts = countsTable.toRecords();
  final countSamples = countsTable.columns.where((c) => c != 'gene').toList();
  print('counts ${counts.length} genes x ${countSamples.length} samples');

  // Read the sample information.
  final coldataTable = bl.toTable(bl.readCsv('data/GSE96870_coldata_cerebellum.csv'));
  var coldata = coldataTable.toRecords();
  print('coldata ${coldata.length} samples x ${coldataTable.columns.length - 1} columns');

  // Read the gene information.
  // Where each gene lies, its Entrez ID, product and kind (gbkey).
  final rowrangesTable = bl.toTable(bl.readTsv('data/GSE96870_rowranges.tsv'));
  final rowranges = rowrangesTable.toRecords();
  print('rowranges ${rowranges.length} genes x ${rowrangesTable.columns.length - 1} columns');
  final tally = <String, int>{};
  for (final g in rowranges) {
    tally.update(g['gbkey'] as String, (n) => n + 1, ifAbsent: () => 1);
  }
  final kinds = [
    for (final k in tally.keys.toList()..sort(bytes)) {'gbkey': k, 'genes': tally[k]}
  ];
  print('kinds of gene: ${words(kinds.map((k) => '${k['gbkey']} ${k['genes']}'), ', ')}');

  // Check that the names match.
  // The samples of the counts must be the samples of coldata, in the same order; the genes of
  // the counts the genes of rowranges.
  print('samples in the same order: ${sameList(countSamples, [for (final s in coldata) s['sample']])}');
  print('genes in the same order: ${sameList(geneNames(counts), geneNames(rowranges))}');
  // If they were not, this puts coldata in the counts' order.
  coldata = [for (final s in countSamples) coldata.firstWhere((r) => r['sample'] == s)];
  print('samples in the same order now: ${sameList(countSamples, [for (final s in coldata) s['sample']])}');

  // Put them together.
  var se = makeSe(counts, countsTable.columns, rowranges, coldata);
  print('se ${se.assay.length} genes x ${se.colData.length} samples');
  // Too few samples, or the genes in another order, are refused.
  String refused(Se Function() make) {
    try {
      make();
      return 'made';
    } on StateError catch (e) {
      return 'refused: ${e.message}';
    }
  }

  print(refused(() => makeSe(counts, countsTable.columns, rowranges, coldata.take(3).toList())));
  final moved = [...rowranges.skip(1), rowranges.first];
  print(refused(() => makeSe(counts, countsTable.columns, moved, coldata)));

  // Look inside.
  print('first gene ${se.assay[0]['gene']}: ${words(countSamples.take(6).map((s) => '${se.assay[0][s]}'))}');
  // Better sample names, of sex, day and mouse, and groups in the course's order.
  final groups = ['Female_Day0', 'Male_Day0', 'Female_Day4', 'Male_Day4', 'Female_Day8', 'Male_Day8'];
  final labelled = [
    for (final s in se.colData)
      {...s, 'Label': '${s['sex']}_${s['time']}_${s['mouse']}', 'Group': '${s['sex']}_${s['time']}'}
  ];
  // Dart's sort does not promise to keep ties in order, so the place breaks ties.
  int rank(int i) => groups.indexOf(labelled[i]['Group'] as String);
  final order = List.generate(labelled.length, (i) => i)
    ..sort((a, b) => rank(a) != rank(b) ? rank(a).compareTo(rank(b)) : a.compareTo(b));
  final colData = [for (final i in order) labelled[i]];
  final assayColumns = ['gene', for (final s in colData) s['sample'] as String];
  se = (
    assay: [
      for (final g in se.assay) {for (final c in assayColumns) c: g[c]}
    ],
    assayColumns: assayColumns,
    rowData: se.rowData,
    colData: colData,
  );
  print('labels in order: ${words(se.colData.map((s) => s['Label']))}');

  // Answer the course's questions.
  // How many samples are infected; the mean count of the first 500 genes in the infected and
  // the other samples; how many female samples are infected and from day 8.
  final infected = se.colData.where((s) => s['infection'] == 'InfluenzaA').toList();
  final others = se.colData.where((s) => s['infection'] == 'NonInfected').toList();
  print('InfluenzaA ${infected.length}, NonInfected ${others.length}');
  final first500 = se.assay.take(500).toList();
  List<double> rowMeans(List<Row> samples) => [
        for (final g in first500) mean([for (final s in samples) g[s['sample']] as num])
      ];
  String f2(num x) => x.toStringAsFixed(2);
  String summaryOf(List<double> v) => 'min ${f2(v.reduce(min))} q1 ${f2(quantile(v, 0.25))} '
      'median ${f2(median(v))} mean ${f2(mean(v))} q3 ${f2(quantile(v, 0.75))} max ${f2(v.reduce(max))}';
  final meansInfected = rowMeans(infected);
  final meansNoninfected = rowMeans(others);
  print('infected: ${summaryOf(meansInfected)}');
  print('not infected: ${summaryOf(meansNoninfected)}');
  final female8 = se.colData
      .where((s) => s['sex'] == 'Female' && s['infection'] == 'InfluenzaA' && s['time'] == 'Day8')
      .length;
  print('female, infected, day 8: $female8');

  // Keep the mRNA genes.
  final keep = [
    for (var i = 0; i < se.rowData.length; i++)
      if (se.rowData[i]['gbkey'] == 'mRNA') i
  ];
  print('mRNA genes ${keep.length} x ${se.colData.length} samples');

  // Look up genes.
  // org.Mm.eg.db's mapIds() gives a gene's symbol from its Entrez ID; the course's gene table
  // has both, so it answers the same.
  final symbol = [
    for (final g in rowranges)
      if ('${g['ENTREZID']}' == '497097') g['gene']
  ];
  print('Entrez 497097 is ${words(symbol)}');
  // The other names of the first six human genes of the hgu95av2 chip, from NCBI Gene: the first,
  // the last and all of them, as mapIds() gives them with multiVals first, last and list.
  final keys = ['10', '100', '1000', '10000', '100008586', '10001'];
  // The annotation package lists a gene's other names in byte order, then its symbol.
  final aliases = [
    for (final g in bl.ncbiSummary(keys, 'gene').cast<Map<String, Object?>>())
      (
        id: g['uid'],
        names: [
          ...((g['otheraliases'] as String).split(', ').where((a) => a.isNotEmpty).toList()..sort(bytes)),
          g['name'] as String,
        ]
      )
  ];
  for (final g in aliases) {
    print('  ${g.id}: first ${g.names.first}, last ${g.names.last}, all ${words(g.names)}');
  }

  // Save the results.
  csv('samples.csv', ['sample', 'Label', 'Group', 'sex', 'time', 'infection', 'mouse'], se.colData);
  csv('gene_types.csv', ['gbkey', 'genes'], kinds);
  print('saved samples.csv gene_types.csv');
}
