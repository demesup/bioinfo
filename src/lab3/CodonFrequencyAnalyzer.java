package lab3;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPInputStream;

public final class CodonFrequencyAnalyzer {

    private static final char[] BASES = {'A', 'C', 'G', 'T'};

    private CodonFrequencyAnalyzer() {
    }

    public static Analysis analyze(Path fastaFile) throws IOException {
        String sequence = readFasta(fastaFile);
        Map<String, Integer> counts = createEmptyCounts();
        int validWindows = 0;
        int skippedWindows = 0;

        for (int start = 0; start <= sequence.length() - 3; start++) {
            String codon = sequence.substring(start, start + 3);
            if (isDnaCodon(codon)) {
                counts.put(codon, counts.get(codon) + 1);
                validWindows++;
            } else {
                skippedWindows++;
            }
        }

        return new Analysis(sequence.length(), validWindows, skippedWindows, counts);
    }

    private static String readFasta(Path fastaFile) throws IOException {
        StringBuilder sequence = new StringBuilder();
        try (InputStream fileInput = Files.newInputStream(fastaFile);
             InputStream input = fastaFile.toString().toLowerCase().endsWith(".gz")
                     ? new GZIPInputStream(fileInput) : fileInput;
             BufferedReader reader = new BufferedReader(
                     new InputStreamReader(input, StandardCharsets.US_ASCII))) {
            String line;
            boolean foundHeader = false;
            while ((line = reader.readLine()) != null) {
                line = line.trim();
                if (line.isEmpty()) {
                    continue;
                }
                if (line.startsWith(">")) {
                    foundHeader = true;
                    continue;
                }
                if (!foundHeader) {
                    throw new IOException("The input is not a FASTA file: missing header line.");
                }
                sequence.append(line.toUpperCase());
            }
        }
        if (sequence.length() == 0) {
            throw new IOException("The FASTA file does not contain a sequence.");
        }
        return sequence.toString();
    }

    private static Map<String, Integer> createEmptyCounts() {
        Map<String, Integer> counts = new LinkedHashMap<>();
        for (char first : BASES) {
            for (char second : BASES) {
                for (char third : BASES) {
                    counts.put("" + first + second + third, 0);
                }
            }
        }
        return counts;
    }

    private static boolean isDnaCodon(String codon) {
        return codon.chars().allMatch(base -> base == 'A' || base == 'C' || base == 'G' || base == 'T');
    }

    public static final class Analysis {
        private final int sequenceLength;
        private final int validWindows;
        private final int skippedWindows;
        private final Map<String, Integer> counts;

        private Analysis(int sequenceLength, int validWindows, int skippedWindows,
                         Map<String, Integer> counts) {
            this.sequenceLength = sequenceLength;
            this.validWindows = validWindows;
            this.skippedWindows = skippedWindows;
            this.counts = counts;
        }

        public int getSequenceLength() {
            return sequenceLength;
        }

        public int getValidWindows() {
            return validWindows;
        }

        public int getSkippedWindows() {
            return skippedWindows;
        }

        public List<Map.Entry<String, Integer>> getTopCodons(int limit) {
            List<Map.Entry<String, Integer>> sorted = new ArrayList<>(counts.entrySet());
            sorted.sort(Map.Entry.<String, Integer>comparingByValue(Comparator.reverseOrder())
                    .thenComparing(Map.Entry::getKey));
            return sorted.subList(0, Math.min(limit, sorted.size()));
        }

        public Map<String, Integer> getCounts() {
            return counts;
        }

        public double frequency(String codon) {
            if (validWindows == 0) {
                return 0.0;
            }
            return (double) counts.get(codon) / validWindows;
        }
    }
}
