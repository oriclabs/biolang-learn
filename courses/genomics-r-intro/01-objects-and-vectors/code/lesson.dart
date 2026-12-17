// Objects, types and vectors: the first steps of the course, in Dart with BioLang.
// No data file: every value is typed in, as the course does.
import 'dart:math';

import 'package:biolang/biolang.dart';

void main() {
  final bl = BioLang.open().session();

  // Create objects.
  // `var` gives a value a name. The course writes `first_value <- 1`.
  var first_value = 1;
  var human_chr_number = 23;
  var gene_name = 'pten';
  var ensemble_url = 'ftp://ftp.ensemblgenomes.org/pub/bacteria/release-39/fasta/bacteria_5_collection/escherichia_coli_b_str_rel606/';
  var human_diploid_chr_num = 2 * human_chr_number;
  print('human_diploid_chr_num $human_diploid_chr_num');
  // A name can be given a new value; the old one is gone.
  gene_name = 'tp53';
  print('gene_name $gene_name');

  // Find the type of an object.
  // BioLang's typeof() names the type each value has once it is in BioLang.
  final chromosome_name = 'chr02';
  final od_600_value = 0.47;
  final chr_position = '1001701';
  final spock = true;
  print('types ${bl.typeof(chromosome_name)} ${bl.typeof(od_600_value)} ${bl.typeof(chr_position)} ${bl.typeof(spock)}');

  // Do arithmetic.
  final golden = (1 + pow(5, 0.5)) / 2;
  print('golden ratio ${golden.toStringAsFixed(6)}');
  print('human_chr_number times 2 ${human_chr_number * 2}');
  print('rounded ${((1 + sqrt(5)) / 2 * 1000).round() / 1000}');

  // Make vectors.
  // R's vector is a Dart list: [ ... ] instead of c( ... ).
  List<String?> snp_genes = ['OXTR', 'ACTN3', 'AR', 'OPRM1'];
  print('snp_genes ${snp_genes.length}: ${snp_genes.join(' ')}');
  var snps = ['rs53576', 'rs1815739', 'rs6152', 'rs1799971'];
  var snp_chromosomes = ['3', '11', 'X', '6'];
  var snp_positions = [8762685, 66560624, 67545785, 154039662];

  // Pick values by their position.
  // Dart counts from 0, R from 1: R's snps[3] is snps[2] here.
  print('third ${snps[2]}');
  print('first to third ${snps.sublist(0, 3).join(' ')}');
  print('first, third and fourth ${[0, 2, 3].map((i) => snps[i]).join(' ')}');

  // Add and remove values.
  snp_genes = [...snp_genes, 'CYP1A1', 'APOA5'];
  print('added ${snp_genes.join(' ')}');
  // R's snp_genes[-6] leaves out the sixth value.
  snp_genes = snp_genes.sublist(0, 5);
  print('removed ${snp_genes.join(' ')}');
  // R fills the gap with NA when it puts a value at position 7: Dart's missing value is null.
  snp_genes = [...snp_genes, null, 'APOA5'];
  String na(List<String?> xs) => xs.map((x) => x ?? 'NA').join(' ');
  print('with a gap ${na(snp_genes)}');

  // Pick values by a test.
  print('above 100 Mb ${snp_positions.where((p) => p > 100000000).join(' ')}');
  print('tests ${snp_positions.map((p) => p > 100000000).join(' ')}');
  final above = [for (var i = 0; i < snp_positions.length; i++) if (snp_positions[i] > 100000000) i];
  print('position of those ${above.map((i) => i + 1).join(' ')} (counted from 1, as R does)');
  final snp_marker_cutoff = 100000000;
  print('above the cutoff ${snp_positions.where((p) => p > snp_marker_cutoff).join(' ')}');

  // Find missing values and members.
  print('missing ${snp_genes.map((g) => g == null).join(' ')}');
  print('in snp_genes ${['ACTN3', 'APOA5', 'actn3'].map((g) => snp_genes.contains(g)).join(' ')}');

  // Grow the vectors together.
  snps = [...snps, 'rs662799'];
  snp_chromosomes = [...snp_chromosomes, '11'];
  snp_positions = [...snp_positions, 116792991];
  print('snps ${snps.join(' ')}');
  print('snp_chromosomes ${snp_chromosomes.join(' ')}');
  print('snp_positions ${snp_positions.join(' ')}');
  snp_genes = [for (var i = 0; i < snp_genes.length; i++) if (i != 4) snp_genes[i], null, null];
  print('snp_genes ${na(snp_genes)}');
  // R turns a mix of text and numbers into text; a Dart list keeps each value's type.
  final combined = <Object?>[snp_genes[0], snps[0], snp_chromosomes[0], snp_positions[0]];
  print('combined ${combined.join(' ')}');

  // Keep related vectors together.
  // R's named list is a Dart map: each field is reached by its name.
  final snp_data = <String, List<Object?>>{
    'genes': snp_genes, 'refference_snp': snps, 'chromosome': snp_chromosomes, 'position': snp_positions,
  };
  print('position ${snp_data['position']!.join(' ')}');
  print('first position ${snp_data['position']![0]}');
}
