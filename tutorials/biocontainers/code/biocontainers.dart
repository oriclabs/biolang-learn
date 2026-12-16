// BioContainers: run seqkit and samtools from your program, each in its own container, and check what they say
// against BioLang reading the same files, from Dart. Needs Docker (or Podman, Singularity or Apptainer).
import 'dart:io';

import 'package:biolang/biolang.dart';

void main() {
  final bl = BioLang.open().session();

  // Step 1: find a container runtime
  final runtime = bl.containerAvailable();
  if (runtime['runtime'] == null) {
    stderr.writeln('No container runtime found: install Docker, Podman, Singularity or Apptainer, and start it.');
    exit(1);
  }
  print('runtime: ${runtime['runtime']}');

  // Step 2: find the tools, and the versions this tutorial uses
  const pinned = {'seqkit': '2.14.0--hb192632_0', 'samtools': '1.25--h9dcdb79_0'};
  for (final MapEntry(key: name, value: version) in pinned.entries) {
    final info = bl.biocontainersInfo(name);
    final listed = bl.biocontainersVersions(name).cast<Map>().map((v) => v['version']).toList();
    // The description is Markdown; its line starting "> " says what the tool does.
    final what = (info['description'] as String).split('\n').firstWhere((line) => line.startsWith('> '));
    print('${info['name']}: ${what.substring(2)}');
    print('  version $version: ${listed.contains(version) ? 'listed' : 'missing'}');
  }

  // Step 3: pull the images
  final seqkit = bl.toolPull('seqkit', pinned['seqkit'])['image'] as String;
  final samtools = bl.toolPull('samtools', pinned['samtools'])['image'] as String;
  print(seqkit);
  print(samtools);

  // Step 4: run seqkit on the reads
  final run = bl.containerRun(seqkit, 'seqkit stats -T -a data/test_1.fastq.gz');
  final lines = (run['stdout'] as String).trim().split('\n');
  final head = lines[0].split('\t'), row = lines[1].split('\t');
  String field(String name) => row[head.indexOf(name)];
  int number(String name) => int.parse(field(name));
  print('seqkit: ${field('num_seqs')} reads, ${field('sum_len')} bases, '
      'lengths ${field('min_len')} to ${field('max_len')}, GC ${field('GC(%)')}%');

  // Step 5: check it against BioLang
  final stats = bl.readStats('data/test_1.fastq.gz');
  final length = stats['length'] as Map;
  final gc = bl.round((stats['gc_content'] as double) * 100, 2) as double;
  print('read directly: ${stats['total_reads']} reads, ${stats['total_bases']} bases, '
      'lengths ${length['min']} to ${length['max']}, GC $gc%');
  final same = number('num_seqs') == stats['total_reads'] && number('sum_len') == stats['total_bases'] &&
      number('min_len') == length['min'] && number('max_len') == length['max'] && double.parse(field('GC(%)')) == gc;
  print('the same: $same');

  // Step 6: run samtools on the alignments, and check it too
  final flags = (bl.containerRun(samtools, 'samtools flagstat data/test.paired_end.sorted.bam')['stdout'] as String).split('\n');
  int count(String what) => int.parse(flags.firstWhere((line) => line.contains(what)).split(' ')[0]);
  final ours = bl.flagstat(bl.readBam('data/test.paired_end.sorted.bam'));
  print('samtools: ${count(' in total')} reads, ${count(' mapped (')} mapped, ${count(' properly paired')} properly paired');
  print('read directly: ${ours['total']} reads, ${ours['mapped']} mapped, ${ours['proper_pair']} properly paired');
  print('the same: ${count(' in total') == ours['total'] && count(' mapped (') == ours['mapped'] && count(' properly paired') == ours['proper_pair']}');

  // Step 7: save what the tools found
  final table = bl.toTable([
    {'tool': 'seqkit', 'measure': 'reads', 'value': number('num_seqs')},
    {'tool': 'seqkit', 'measure': 'bases', 'value': number('sum_len')},
    {'tool': 'samtools', 'measure': 'reads', 'value': count(' in total')},
    {'tool': 'samtools', 'measure': 'mapped', 'value': count(' mapped (')},
    {'tool': 'samtools', 'measure': 'properly paired', 'value': count(' properly paired')},
  ]);
  bl.writeCsv(table, 'out/dart-tools.csv');
  print('saved ${bl.nrow(bl.readCsv('out/dart-tools.csv'))} rows');

  bl.close();
}
