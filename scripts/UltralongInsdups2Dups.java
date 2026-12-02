import java.util.*;
import java.util.zip.GZIPInputStream;
import java.io.*;


/**
 * The program converts every INSDUP record, assumed to currently be in INS 
 * form, back to its DUP form, using its `INSDUP_POS` and `INSDUP_SVLEN` INFO
 * fields.
 * 
 * Remark: the output VCF is not necessarily sorted.
 */
public class UltralongInsdups2Dups {
    
    /**
     * @param args
     */
    public static void main(String[] args) throws IOException {
        final String INPUT_VCF_GZ = args[0];
        
        int i;
        int insdupPos, insdupLen, nRecords, nInsdup;
        String str, info;
        BufferedReader br;
        String[] tokens;

        br = new BufferedReader( new InputStreamReader( (INPUT_VCF_GZ.length()>=7&&INPUT_VCF_GZ.substring(INPUT_VCF_GZ.length()-7).equalsIgnoreCase(".vcf.gz")) ? new GZIPInputStream(new FileInputStream(INPUT_VCF_GZ)) : new FileInputStream(INPUT_VCF_GZ) ) );
        str=br.readLine(); nRecords=0; nInsdup=0;
        while (str!=null) {
            if (str.charAt(0)=='#') {
                System.out.println(str);
                str=br.readLine();
                continue;
            }
            nRecords++;
            if (str.indexOf("INSDUP")<0) System.out.println(str);
            else {
                nInsdup++;
                tokens=str.split("\t");
                info=tokens[7];
                insdupPos=Integer.parseInt(getInfoField(info,"INSDUP_POS"));
                insdupLen=Integer.parseInt(getInfoField(info,"INSDUP_SVLEN"));
                tokens[1]=insdupPos+"";
                tokens[3]="N";
                tokens[4]="<DUP>";
                info=addOrReplaceInfoField(info,"SVTYPE","DUP");
                info=addOrReplaceInfoField(info,"SVLEN",insdupLen+"");
                info=deleteInfoField(info,"INSDUP_POS");
                info=deleteInfoField(info,"INSDUP_SVLEN");
                info=deleteInfoField(info,"END");
                tokens[7]=info;
                System.out.print(tokens[0]);
                for (i=1; i<tokens.length; i++) System.out.print("\t"+tokens[i]);
                System.out.println();
            }
            str=br.readLine();
        }
        br.close();
        System.err.println(nInsdup+" INSDUP_INS->DUP conversions out of "+nRecords+" total records ("+String.format("%.2f",(100.0*nInsdup)/nRecords)+"%).");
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


    private static final String addOrReplaceInfoField(String info, String field, String newValue) {
		final int FIELD_LENGTH = field.length()+1;
        int p, q;
        
        if (info.equals(".")) return field+"="+newValue;
        p=-FIELD_LENGTH;
        do { p=info.indexOf(field+"=",p+FIELD_LENGTH); }
        while (p>0 && info.charAt(p-1)!=';');
		if (p<0) return info+";"+field+"="+newValue;
		q=info.indexOf(";",p+FIELD_LENGTH);
        if (q>=0) return info.substring(0,p+FIELD_LENGTH)+newValue+info.substring(q);
        else return info.substring(0,p+FIELD_LENGTH)+newValue;
	}


    private static final String deleteInfoField(String info, String field) {
		final int FIELD_LENGTH = field.length()+1;
        int p, q;
        
        if (info.equals(".")) return info;
        p=-FIELD_LENGTH;
        do { p=info.indexOf(field+"=",p+FIELD_LENGTH); }
        while (p>0 && info.charAt(p-1)!=';');
		if (p<0) return info;
		q=info.indexOf(";",p+FIELD_LENGTH);
        if (q>=0) return info.substring(0,p)+info.substring(q+1);
        else return p>0?info.substring(0,p-1):"";
	}

}