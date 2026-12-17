all_sequences.fasta is the sequences passed qc before clustering
makeblastdb -in all_sequences.fasta -dbtype nucl -parse_seqids -out all_sequences.fasta
