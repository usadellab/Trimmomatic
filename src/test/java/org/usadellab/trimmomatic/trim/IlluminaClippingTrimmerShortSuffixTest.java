package org.usadellab.trimmomatic.trim;

import static org.junit.jupiter.api.Assertions.assertNull;
import static org.mockito.Mockito.mock;

import org.junit.jupiter.api.Test;
import org.usadellab.trimmomatic.fastq.FastqRecord;
import org.usadellab.trimmomatic.util.Logger;

public class IlluminaClippingTrimmerShortSuffixTest {

	@Test
	public void testReadStartingWithTheEndOfAShortAdapterIsClipped() {
		Logger logger = mock(Logger.class);
		IlluminaClippingTrimmer trimmer = new IlluminaClippingTrimmer(logger, 2, 30, 5, 8, false);
		trimmer.addClippingSeq(trimmer.new IlluminaShortClippingSeq("TTGCTATGTCTCCAA"), true, false);

		// The first ten bases of the read are the last ten bases of the adapter
		String seq = "ATGTCTCCAA" + "GACGTTCAGGCATCGATCGGACTTACGGTA";
		String qual = "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII";
		FastqRecord rec = new FastqRecord("head", seq, "", qual, 33);

		FastqRecord[] result = trimmer.processRecords(new FastqRecord[] { rec });

		assertNull(result[0]);
	}
}
