package lab2;

import java.util.Arrays;
import java.util.stream.Collectors;

public class Main {
    void main() {
        String seq = "AUGGCCAUUGUAAUGGGCCGCUGAAAGGGUGCCCGAUAG";
        String cleanSeq = seq.trim().toUpperCase().replaceAll("\\s+", "");
        try {
            if (!cleanSeq.matches("[AUGC]*")) {
                String illegalChars = cleanSeq.replaceAll("[AUGC]", "");
                throw new IllegalArgumentException("Wrong sequence, illegal chars: " + illegalChars);
            }
            if ((cleanSeq.length() % 3) != 0) {
                throw new IllegalArgumentException("Not made of trios");
            }
        } catch (RuntimeException e) {
            throw new RuntimeException(e);
        }

        String protein = Arrays.stream(cleanSeq.split("(?<=\\G.{3})"))
                .map(BioTranslation.Trio::valueOf)
                .map(BioTranslation.Trio::getAminoAcid)
                .takeWhile(aa -> aa != BioTranslation.AminoAcid.Stop)
                .map(Enum::name)
                .collect(Collectors.joining(" "));

        System.out.println(protein);
    }

}