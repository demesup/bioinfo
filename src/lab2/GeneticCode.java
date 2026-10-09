package lab2;

public class GeneticCode {

    public enum AminoAcid {
        Phe, Leu, Ile, Met, Val, Ser, Pro, Thr, Ala, Tyr,
        His, Gln, Asn, Lys, Asp, Glu, Cys, Trp, Arg, Gly, Stop
    }

    public enum Codon {
        UUU(AminoAcid.Phe), UUC(AminoAcid.Phe), UUA(AminoAcid.Leu), UUG(AminoAcid.Leu),
        UCU(AminoAcid.Ser), UCC(AminoAcid.Ser), UCA(AminoAcid.Ser), UCG(AminoAcid.Ser),
        UAU(AminoAcid.Tyr), UAC(AminoAcid.Tyr), UAA(AminoAcid.Stop), UAG(AminoAcid.Stop),
        UGU(AminoAcid.Cys), UGC(AminoAcid.Cys), UGA(AminoAcid.Stop), UGG(AminoAcid.Trp),

        CUU(AminoAcid.Leu), CUC(AminoAcid.Leu), CUA(AminoAcid.Leu), CUG(AminoAcid.Leu),
        CCU(AminoAcid.Pro), CCC(AminoAcid.Pro), CCA(AminoAcid.Pro), CCG(AminoAcid.Pro),
        CAU(AminoAcid.His), CAC(AminoAcid.His), CAA(AminoAcid.Gln), CAG(AminoAcid.Gln),
        CGU(AminoAcid.Arg), CGC(AminoAcid.Arg), CGA(AminoAcid.Arg), CGG(AminoAcid.Arg),

        AUU(AminoAcid.Ile), AUC(AminoAcid.Ile), AUA(AminoAcid.Ile), AUG(AminoAcid.Met),
        ACU(AminoAcid.Thr), ACC(AminoAcid.Thr), ACA(AminoAcid.Thr), ACG(AminoAcid.Thr),
        AAU(AminoAcid.Asn), AAC(AminoAcid.Asn), AAA(AminoAcid.Lys), AAG(AminoAcid.Lys),
        AGU(AminoAcid.Ser), AGC(AminoAcid.Ser), AGA(AminoAcid.Arg), AGG(AminoAcid.Arg),

        GUU(AminoAcid.Val), GUC(AminoAcid.Val), GUA(AminoAcid.Val), GUG(AminoAcid.Val),
        GCU(AminoAcid.Ala), GCC(AminoAcid.Ala), GCA(AminoAcid.Ala), GCG(AminoAcid.Ala),
        GAU(AminoAcid.Asp), GAC(AminoAcid.Asp), GAA(AminoAcid.Glu), GAG(AminoAcid.Glu),
        GGU(AminoAcid.Gly), GGC(AminoAcid.Gly), GGA(AminoAcid.Gly), GGG(AminoAcid.Gly);

        private final AminoAcid aminoAcid;

        Codon(AminoAcid aminoAcid) {
            this.aminoAcid = aminoAcid;
        }

        public AminoAcid getAminoAcid() {
            return this.aminoAcid;
        }
    }
}
