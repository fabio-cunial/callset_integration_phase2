import java.util.*;
import java.io.*;
import java.util.zip.GZIPInputStream;


/**
 * Written by Opus 5.5 Medium.
 * 
 * Given an intra-chromosomal-BND-only VCF and a VCF with only DEL, INS, DUP,
 * INV records, the program prints to STDOUT all and only the records of the
 * BND VCF that do not match any breakend implied by the SV VCF.
 *
 * Every BND is represented as an unordered pair of locations {x,y} on the same
 * chromosome, without orientation and without inserted sequence. Every SV
 * record is decomposed into its constituent breakends, represented in the same
 * way (POS is the padding base before the event, L is the SV length):
 *
 * - DEL: {POS, POS+L+1};
 * - DUP: {POS+1, POS+L};
 * - INV: {POS, POS+L} and {POS+1, POS+L+1}.
 *
 * INS records are ignored, since each of their two breakends has just one
 * location on the reference (the other being in the inserted sequence).
 *
 * Two pairs {x1,y1} and {x2,y2} (with x1<=y1 and x2<=y2) on the same
 * chromosome match iff |x1-x2|<=MAX_DISTANCE and |y1-y2|<=MAX_DISTANCE.
 *
 * Remarks:
 * 1. the SV VCF is loaded in memory, the BND VCF is streamed;
 * 2. the output VCF has the same header and record order as the input BND VCF;
 * 3. BND records whose ALT cannot be parsed are discarded; inter-chromosomal
 *    BND records cannot match any SV, so they are always printed in output;
 * 4. SV records that are INS, or that have an unsupported SVTYPE, or whose
 *    length cannot be determined, are ignored;
 * 5. SVTYPE is taken from INFO, or from a symbolic ALT, or from REF/ALT
 *    lengths; L is taken from SVLEN, or from REF/ALT lengths, or from END.
 */
public class CleanIntrachromosomalBnds {

    /**
     * @param args
     * 0: input BND VCF (possibly .vcf.gz);
     * 1: input SV VCF with only DEL,INS,DUP,INV records (possibly .vcf.gz);
     * 2: max distance between corresponding locations of matching BNDs.
     */
    public static void main(String[] args) throws IOException {
        final String BND_VCF_GZ = args[0];
        final String SV_VCF_GZ = args[1];
        final int MAX_DISTANCE = Integer.parseInt(args[2]);

        int pos, length, mate, x, y;
        int nSvInput, nSvSkipped, nSvBreakends, nBndInput, nBndUnrecognized, nBndInter, nBndMatched, nBndOutput;
        String str, svType, mateChrom;
        BufferedReader br;
        LongList list;
        HashMap<String,LongList> breakends;
        String[] tokens;
        int[] tmpArray = new int[1];

        // 1. Loading the breakends of every SV
        breakends = new HashMap<String,LongList>();
        br=openVcf(SV_VCF_GZ);
        nSvInput=0; nSvSkipped=0; nSvBreakends=0;
        str=br.readLine();
        while (str!=null) {
            if (str.charAt(0)=='#') { str=br.readLine(); continue; }
            nSvInput++;
            tokens=str.split("\t");
            svType=getSvType(tokens); length=getSvLength(tokens);
            if (svType==null || length<0 || !(svType.equals("DEL")||svType.equals("DUP")||svType.equals("INV"))) { nSvSkipped++; str=br.readLine(); continue; }
            pos=Integer.parseInt(tokens[1]);
            list=breakends.get(tokens[0]);
            if (list==null) { list = new LongList(); breakends.put(tokens[0],list); }
            if (svType.equals("DEL")) { list.add(pos,pos+length+1); nSvBreakends++; }
            else if (svType.equals("DUP")) { list.add(pos+1,pos+length); nSvBreakends++; }
            else { list.add(pos,pos+length); list.add(pos+1,pos+length+1); nSvBreakends+=2; }  // INV
            str=br.readLine();
        }
        br.close();
        breakends.forEach((k,v) -> v.sort());

        // 2. Printing unmatched BNDs
        br=openVcf(BND_VCF_GZ);
        nBndInput=0; nBndUnrecognized=0; nBndInter=0; nBndMatched=0; nBndOutput=0;
        str=br.readLine();
        while (str!=null) {
            if (str.charAt(0)=='#') { System.out.println(str); str=br.readLine(); continue; }
            nBndInput++;
            tokens=str.split("\t");
            mateChrom=parseBnd(tokens[4],tmpArray);
            if (mateChrom==null) { nBndUnrecognized++; str=br.readLine(); continue; }
            if (!mateChrom.equals(tokens[0])) {
                nBndInter++;
                System.out.println(str); nBndOutput++;
                str=br.readLine(); continue;
            }
            pos=Integer.parseInt(tokens[1]); mate=tmpArray[0];
            x=Math.min(pos,mate); y=Math.max(pos,mate);
            list=breakends.get(tokens[0]);
            if (list!=null && list.isMatched(x,y,MAX_DISTANCE)) nBndMatched++;
            else { System.out.println(str); nBndOutput++; }
            str=br.readLine();
        }
        br.close();
        if (nBndInput!=nBndUnrecognized+nBndMatched+nBndOutput) {
            System.err.println("ERROR: nBndInput = "+nBndInput+" != nBndUnrecognized+nBndMatched+nBndOutput = "+(nBndUnrecognized+nBndMatched+nBndOutput));
            System.exit(1);
        }

        // Basic counts
        System.err.println(nSvInput+" total SV records, "+nSvSkipped+" skipped ("+((nSvSkipped*100.0)/nSvInput)+"%), "+nSvBreakends+" breakends loaded.");
        System.err.println(nBndUnrecognized+" BND records discarded because of unrecognized ALT ("+((nBndUnrecognized*100.0)/nBndInput)+"%).");
        System.err.println(nBndInter+" inter-chromosomal BND records kept ("+((nBndInter*100.0)/nBndInput)+"%).");
        System.err.println(nBndMatched+" BND records that match an SV ("+((nBndMatched*100.0)/nBndInput)+"%).");
        System.err.println(nBndInput+" total input BND records");
        System.err.println(nBndOutput+" total output BND records ("+((nBndOutput*100.0)/nBndInput)+"%).");
    }


    private static final BufferedReader openVcf(String path) throws IOException {
        return new BufferedReader( new InputStreamReader( (path.length()>=7&&path.substring(path.length()-7).equalsIgnoreCase(".vcf.gz")) ? new GZIPInputStream(new FileInputStream(path)) : new FileInputStream(path) ) );
    }


    /**
     * Ignores orientation and inserted sequence.
     *
     * @return the CHROM of the mate breakend, and stores its POS in `out[0]`;
     * NULL if `alt` is not a recognized BND.
     */
    private static final String parseBnd(String alt, int[] out) {
        char separator;
        int p, q;
        int first;

        p=alt.indexOf('['); q=alt.indexOf(']'); first=-1; separator='_';
        if (p>=0) { separator='['; first=p; }
        else if (q>=0) { separator=']'; first=q; }
        else return null;
        q=alt.indexOf(separator,first+1);
        if (q<0) return null;
        p=alt.lastIndexOf(':',q);  // Contig names might contain ':'
        if (p<=first) return null;
        out[0]=Integer.parseInt(alt.substring(p+1,q));
        return alt.substring(first+1,p);
    }


    /**
     * @return the SVTYPE from INFO, or from a symbolic ALT (e.g. <DUP:TANDEM>
     * gives DUP), or from REF/ALT lengths; NULL if it cannot be determined.
     */
    private static final String getSvType(String[] tokens) {
        int p, q;
        String svType, alt;

        svType=getInfoField(tokens[7],"SVTYPE");
        if (svType!=null) return svType;
        alt=tokens[4];
        if (alt.charAt(0)=='<') {
            p=alt.indexOf(':'); q=alt.indexOf('>');
            if (q<0) return null;
            return alt.substring(1,(p>0&&p<q)?p:q);
        }
        if (alt.indexOf('[')>=0 || alt.indexOf(']')>=0) return null;
        if (tokens[3].length()>alt.length()) return "DEL";
        else if (tokens[3].length()<alt.length()) return "INS";
        else return null;
    }


    /**
     * @return the absolute SV length from SVLEN, or from REF/ALT lengths, or
     * from END; -1 if it cannot be determined.
     */
    private static final int getSvLength(String[] tokens) {
        int p;
        String value;

        value=getInfoField(tokens[7],"SVLEN");
        if (value!=null) {
            p=value.indexOf(',');
            return Math.abs(Integer.parseInt(p>=0?value.substring(0,p):value));
        }
        if (tokens[4].charAt(0)!='<') return Math.abs(tokens[3].length()-tokens[4].length());
        value=getInfoField(tokens[7],"END");
        if (value!=null) return Math.abs(Integer.parseInt(value)-Integer.parseInt(tokens[1]));
        return -1;
    }


    /**
	 * @return NULL if $field$ does not occur in $info$.
	 */
	private static final String getInfoField(String info, String field) {
		final int FIELD_LENGTH = field.length()+1;
        int p, q;

        p=-FIELD_LENGTH;
        do { p=info.indexOf(field+"=",p+FIELD_LENGTH); }
        while (p>0 && info.charAt(p-1)!=';');
		if (p<0) return null;
		q=info.indexOf(";",p+FIELD_LENGTH);
		return info.substring(p+FIELD_LENGTH,q<0?info.length():q);
	}


    /**
     * A growable array of pairs of locations {x,y}, with x<=y, packed into a
     * long as x<<32|y, so that sorting the longs sorts the pairs by x then y.
     */
    private static class LongList {
        private long[] array;
        private int size;

        public LongList() { array = new long[1024]; size=0; }

        /**
         * Negative locations are clamped to zero.
         */
        public final void add(int x, int y) {
            int tmp;

            if (x<0) x=0;
            if (y<0) y=0;
            if (x>y) { tmp=x; x=y; y=tmp; }
            if (size==array.length) array=Arrays.copyOf(array,array.length<<1);
            array[size++]=(((long)x)<<32)|y;
        }

        public final void sort() { Arrays.sort(array,0,size); }

        /**
         * Assumes the list to be sorted.
         *
         * @return TRUE iff some pair {x',y'} in the list satisfies
         * |x-x'|<=maxDistance and |y-y'|<=maxDistance.
         */
        public final boolean isMatched(int x, int y, int maxDistance) {
            final long fromX = Math.max((long)x-maxDistance,0L);
            final long toX = (long)x+maxDistance;
            int i, low, high, mid;
            long key;

            // First element with first location >= fromX
            key=fromX<<32; low=0; high=size;
            while (low<high) {
                mid=(low+high)>>>1;
                if (array[mid]<key) low=mid+1;
                else high=mid;
            }
            for (i=low; i<size && (array[i]>>>32)<=toX; i++) {
                if (Math.abs((array[i]&0xFFFFFFFFL)-y)<=maxDistance) return true;
            }
            return false;
        }
    }

}
