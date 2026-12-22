// Background and metadata: what the course's table says about the clones of the Ara-3
// population of the E. coli long-term evolution experiment, one row a clone, and which three
// of them the course goes on to work with.
import 'package:biolang/biolang.dart';

void main() {
  final bl = BioLang.open().session();

  // Read the metadata.
  final table = bl.readCsv('data/Ecoli_metadata_composite.csv') as BlTable;
  final meta = table.toRecords();

  print('rows ${table.length} columns ${table.columns.length}');
  print('columns ${table.columns.join(' ')}');

  // How many generations are there?
  final counts = <int, int>{};
  for (final m in meta) {
    counts.update(m['generation'] as int, (n) => n + 1, ifAbsent: () => 1);
  }
  final generations = counts.keys.toList()..sort();

  print('generations ${generations.length}, from ${generations.first} to ${generations.last}');

  // How many clones use citrate, and how many are mutators?
  final cit = meta.where((m) => m['cit'] == 'plus').length;
  final mutators = meta.where((m) => m['mutator'] == 'plus').length;

  print('citrate+ $cit');
  print('mutators $mutators');

  // Which three clones does the course work with?
  const runs = ['SRR2589044', 'SRR2584863', 'SRR2584866'];
  const keep = ['run', 'strain', 'generation', 'mutator', 'cit', 'read_type', 'read_length', 'sequencing_depth'];
  final three = [
    for (final m in meta)
      if (runs.contains(m['run'])) {for (final k in keep) k: m[k]}
  ]..sort((a, b) => (a['generation'] as int).compareTo(b['generation'] as int));

  for (final m in three) {
    print('${m['run']} ${m['strain']} generation ${m['generation']} mutator ${m['mutator']} ${m['read_type']} ${m['read_length']} bp depth ${m['sequencing_depth']}');
  }

  // Save the results.
  bl.writeCsv(BlTable(['generation', 'clones'], [for (final g in generations) [g, counts[g]]]), 'generations.csv');

  bl.writeCsv(BlTable.fromRecords(three), 'samples.csv');
}
