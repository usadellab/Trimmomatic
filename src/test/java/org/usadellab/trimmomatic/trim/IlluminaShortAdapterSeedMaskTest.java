package org.usadellab.trimmomatic.trim;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.mockito.Mockito.mock;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.usadellab.trimmomatic.fastq.FastqRecord;
import org.usadellab.trimmomatic.util.Logger;

/**
 * Issue #96: the padding behind a short adapter (under 16 bases) must not count as seed
 * mismatches when only the end of the adapter overlaps the start of the read.
 */
public class IlluminaShortAdapterSeedMaskTest {
	private static final String ADAPTER = "TTGCTATGTCTCCAA";
	private static final String INSERT = "TAACGAGGACTACTATGTGGTAATTCCATC";

	private FastqRecord trim(String seq, int seedMismatches, int threshold) {
		IlluminaClippingTrimmer trimmer = new IlluminaClippingTrimmer(mock(Logger.class), seedMismatches, 30, threshold,
				8, false);
		trimmer.addClippingSeq(trimmer.new IlluminaShortClippingSeq(ADAPTER), true, false);

		FastqRecord rec = new FastqRecord("r", seq, "", "I".repeat(seq.length()), 33);
		return trimmer.processRecords(new FastqRecord[] { rec })[0];
	}

	@ParameterizedTest
	@CsvSource({ "5,2,5", "5,0,5", "4,1,6", "3,1,6", "3,1,7", "1,0,8" })
	public void testAdapterEndAtReadStartDropsTheRead(int missingBases, int seedMismatches, int threshold) {
		assertNull(trim(ADAPTER.substring(missingBases) + INSERT, seedMismatches, threshold));
	}

	@Test
	public void testRealMismatchesStillCountAgainstTheSeed() {
		// 10 base overlap with one mismatch at its last base, the first 9 bases alone pass the threshold
		String seq = "ATGTCTCCAT" + INSERT;

		assertNotNull(trim(seq, 0, 5));
		assertNull(trim(seq, 1, 5));
	}

	@Test
	public void testFullAdapterInsideReadIsClippedAtItsStart() {
		assertEquals(INSERT, trim(INSERT + ADAPTER + "GGGGGGGG", 2, 5).getSequence());
	}

	@Test
	public void testMismatchAtAdapterStartInsideReadCounts() {
		String seq = INSERT + "A" + ADAPTER.substring(1) + "GGGGGGGG";

		assertEquals(seq, trim(seq, 0, 5).getSequence());
		assertEquals(INSERT, trim(seq, 1, 5).getSequence());
	}

	@Test
	public void testMismatchesAtReadEndCount() {
		// The read ends inside the adapter, with a mismatch at the first and the last base
		String seq = INSERT + "ATGCTATGTCA";

		assertEquals(seq, trim(seq, 0, 5).getSequence());
	}

	@Test
	public void testReadWithoutAdapterIsKept() {
		assertEquals(INSERT, trim(INSERT, 2, 5).getSequence());
	}
}
