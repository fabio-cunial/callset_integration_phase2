import java.util.*;
import java.util.zip.GZIPInputStream;
import java.io.*;


/**
 * Just ensures that the correct value of END is present in every record.
 * Input records are all assumed to have a correct SVLEN field.
 */
public class AddEnd {
    
    /**
     * @param args
     */
    public static void main(String[] args) throws IOException {
        final String INPUT_VCF_GZ = args[0];
        
        final int QUANTUM = 5000;  // Arbitrary
        
        boolean endFound;
        int i;
        int pos, svlen, end, nRecords, nNoEnd, nWrongEnd;
        String str, info, svtype, endStr;
        BufferedReader br;
        String[] tokens;
        
        br = new BufferedReader( new InputStreamReader( INPUT_VCF_GZ.substring(INPUT_VCF_GZ.length()-7).equalsIgnoreCase(".vcf.gz") ? new GZIPInputStream(new FileInputStream(INPUT_VCF_GZ)) : new FileInputStream(INPUT_VCF_GZ) ) );
        str=br.readLine(); nRecords=0; endFound=false; nNoEnd=0; nWrongEnd=0;
        while (str!=null) {
            if (str.charAt(0)=='#') {
                if (str.indexOf("INFO=<ID=END,")>=0) endFound=true;
                if (!endFound && str.substring(0,6).equals("#CHROM")) System.out.println("##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position of the structural variant described in this record\">");
                System.out.println(str);
                str=br.readLine();
                continue;
            }
            nRecords++;
            if (nRecords%QUANTUM==0) System.err.println("Processed "+nRecords+" records");
            tokens=str.split("\t");
            pos=Integer.parseInt(tokens[1]);  // 1-based, previous base in REF.
            info=tokens[7];
            svtype=getInfoField(info,"SVTYPE");
            svlen=Math.abs(Integer.parseInt(getInfoField(info,"SVLEN")));
            if (svtype.equalsIgnoreCase("INS")) end=pos;
            else end=pos+svlen;
            endStr=getInfoField(info,"END");
            if (endStr==null) { nNoEnd++; info+=";END="+end; }
            else if (Integer.parseInt(endStr)!=end) {
                System.err.println("Call "+tokens[2]+" has wrong END: "+endStr+" != "+end);
                nWrongEnd++;
                info=replaceInfoField(info,"END",end+"");
            }
            tokens[7]=info;
            
            // Outputting
            System.out.print(tokens[0]);
            for (i=1; i<tokens.length; i++) { System.out.print('\t'); System.out.print(tokens[i]); }
            System.out.println();
            
            // Next iteration
            str=br.readLine();
        }
        br.close();
        System.err.println("nRecords="+nRecords);
        System.err.println("nNoEnd="+nNoEnd+" ("+((100.0*nNoEnd)/nRecords)+"% of nRecords)");
        System.err.println("nWrongEnd="+nWrongEnd+" ("+((100.0*nWrongEnd)/nRecords)+"% of nRecords)");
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
     * @return `info` if `field` does not occur in `info`.
     */
	private static final String replaceInfoField(String info, String field, String newValue) {
		final int FIELD_LENGTH = field.length()+1;
        int p, q;
    
        p=-FIELD_LENGTH;
        do { p=info.indexOf(field+"=",p+FIELD_LENGTH); }
        while (p>0 && info.charAt(p-1)!=';');
		if (p<0) return info;
		q=info.indexOf(";",p+FIELD_LENGTH);
		return info.substring(0,p+FIELD_LENGTH)+newValue+(q>=0?info.substring(q):"");
	}

}