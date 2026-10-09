package lab2;

import java.util.List;

public class Main {
    void main() {
        String seq = "AUGGCCAUUGUAAUGGGCCGCUGAAAGGGUGCCCGAUAG";
        List<String> frames = BioTranslator.translateAllFrames(seq);

        for (int i = 0; i < frames.size(); i++) {
            System.out.printf("Frame %d: %s%n", i + 1, frames.get(i));
        }
    }
}