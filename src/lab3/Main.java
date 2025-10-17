package lab3;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.stream.Collectors;
import java.util.stream.Stream;

public final class Main {

    private static final Path DEFAULT_ROOT = Path.of("resources");
    private static final List<String> FASTA_SUFFIXES =
            List.of(".fna", ".fa", ".fasta", ".fna.gz", ".fa.gz", ".fasta.gz");

    private Main() {
    }

    public static void main(String[] args) {
        if (args.length > 1) {
            System.err.println("Usage: java lab3.Main [folder-or-fasta-file]");
            System.exit(1);
        }

        Path root = args.length == 1 ? Path.of(args[0]) : DEFAULT_ROOT;
        boolean failed = false;

        try {
            List<Path> files = findFastaFiles(root);
            if (files.isEmpty()) {
                System.err.println("No FASTA files found under " + root.toAbsolutePath());
                System.exit(1);
            }

            for (Path file : files) {
                try {
                    CodonFrequencyAnalyzer.Analysis analysis = CodonFrequencyAnalyzer.analyze(file);
                    printResults(file, analysis);
                } catch (IOException | IllegalArgumentException exception) {
                    failed = true;
                    System.err.println("Could not analyse " + file + ": " + exception.getMessage());
                }
            }
        } catch (IOException exception) {
            System.err.println("Could not scan " + root + ": " + exception.getMessage());
            System.exit(1);
        }

        if (failed) {
            System.exit(1);
        }
    }

    /**
     * Finds FASTA files under {@code root} (recursively). A compressed copy is skipped when a
     * plain file with the same name is also found, so the same genome is not analysed twice.
     */
    private static List<Path> findFastaFiles(Path root) throws IOException {
        if (Files.isRegularFile(root)) {
            return List.of(root);
        }
        if (!Files.isDirectory(root)) {
            throw new IOException("path does not exist: " + root);
        }

        List<Path> candidates;
        try (Stream<Path> paths = Files.walk(root)) {
            candidates = paths
                    .filter(Files::isRegularFile)
                    .filter(path -> isFastaName(path.getFileName().toString()))
                    .sorted()
                    .collect(Collectors.toList());
        }

        Set<String> plainNames = candidates.stream()
                .map(path -> path.getFileName().toString())
                .filter(name -> !name.toLowerCase().endsWith(".gz"))
                .collect(Collectors.toSet());

        return candidates.stream()
                .filter(path -> !isGzipWithPlainCopy(path.getFileName().toString(), plainNames))
                .collect(Collectors.toList());
    }

    private static boolean isFastaName(String name) {
        String lower = name.toLowerCase();
        return FASTA_SUFFIXES.stream().anyMatch(lower::endsWith);
    }

    private static boolean isGzipWithPlainCopy(String name, Set<String> plainNames) {
        return name.toLowerCase().endsWith(".gz")
                && plainNames.contains(name.substring(0, name.length() - ".gz".length()));
    }

    private static void printResults(Path file, CodonFrequencyAnalyzer.Analysis analysis) {
        System.out.println("File: " + file);
        System.out.println("Codon frequency analysis");
        System.out.println("------------------------");
        System.out.println("Sequence length: " + analysis.getSequenceLength());
        System.out.println("Valid 3-base windows: " + analysis.getValidWindows());
        System.out.println("Skipped windows: " + analysis.getSkippedWindows());

        System.out.println();
        System.out.println("Top 10 codons:");
        System.out.printf("%-6s %10s %12s%n", "Codon", "Count", "Frequency");
        for (Map.Entry<String, Integer> entry : analysis.getTopCodons(10)) {
            System.out.printf("%-6s %10d %11.4f%%%n",
                    entry.getKey(), entry.getValue(), analysis.frequency(entry.getKey()) * 100);
        }

        System.out.println();
        System.out.println("All 64 codons:");
        System.out.printf("%-6s %10s %12s%n", "Codon", "Count", "Frequency");
        for (Map.Entry<String, Integer> entry : analysis.getCounts().entrySet()) {
            System.out.printf("%-6s %10d %11.4f%%%n",
                    entry.getKey(), entry.getValue(), analysis.frequency(entry.getKey()) * 100);
        }
        System.out.println();
    }
}
