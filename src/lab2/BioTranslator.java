package lab2;

import java.util.Arrays;
import java.util.List;
import java.util.stream.Collectors;
import java.util.stream.IntStream;

public final class BioTranslator {

    private BioTranslator() {
    }

    public static String translate(String cleanSeq) {
        if (!cleanSeq.matches("[AUGC]*")) {
            String illegalChars = cleanSeq.replaceAll("[AUGC]", "");
            throw new IllegalArgumentException("Wrong sequence, illegal chars: " + illegalChars);
        }
        if ((cleanSeq.length() % 3) != 0) {
            throw new IllegalArgumentException("Seq len must be a multiple of 3. Length: " + cleanSeq.length());
        }
        if (cleanSeq.isEmpty()) {
            return "";
        }

        return Arrays.stream(cleanSeq.split("(?<=\\G.{3})"))
                .map(GeneticCode.Codon::valueOf)
                .map(GeneticCode.Codon::getAminoAcid)
                .takeWhile(aa -> aa != GeneticCode.AminoAcid.Stop)
                .map(Enum::name)
                .collect(Collectors.joining(" "));
    }

    public static String translateFrame(String rawSeq, int frame) {
        if (frame < 1 || frame > 3) {
            throw new IllegalArgumentException("Frame must be 1, 2, or 3");
        }

        String cleanSeq = rawSeq.trim().toUpperCase().replaceAll("\\s+", "");
        int offset = frame - 1;

        if (cleanSeq.length() <= offset) {
            return "";
        }

        String framedSeq = cleanSeq.substring(offset);
        int validLength = framedSeq.length() - (framedSeq.length() % 3);

        return translate(framedSeq.substring(0, validLength));
    }

    public static List<String> translateAllFrames(String rawSeq) {
        return IntStream.rangeClosed(1, 3)
                .mapToObj(frame -> translateFrame(rawSeq, frame))
                .collect(Collectors.toList());
    }
}