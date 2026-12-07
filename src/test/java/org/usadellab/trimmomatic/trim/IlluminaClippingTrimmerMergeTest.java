package org.usadellab.trimmomatic.trim;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.mockito.Mockito.mock;

import org.junit.jupiter.api.Test;
import org.usadellab.trimmomatic.fastq.FastqRecord;
import org.usadellab.trimmomatic.util.Logger;

public class IlluminaClippingTrimmerMergeTest {

	private String makeSequence(int len) {
		StringBuilder sb = new StringBuilder(len);
		String pattern = "ACGT";
		for (int i = 0; i < len; i++)
			sb.append(pattern.charAt(i % 4));
		return sb.toString();
	}

	private String makeQuality(char c, int len) {
		StringBuilder sb = new StringBuilder(len);
		for (int i = 0; i < len; i++)
			sb.append(c);
		return sb.toString();
	}

	@Test
	public void testMergeLowQualityMismatch() {
		// This test targets the calculateMaximumRange logic.
		// We want a sequence of matches interrupted by a low-quality mismatch.
		// If merging works, the score should be high enough to trigger clipping.
		
		Logger logger = mock(Logger.class);
		// minSequenceLikelihood = 10. 
		IlluminaClippingTrimmer trimmer = new IlluminaClippingTrimmer(logger, 2, 30, 10, 8, false);
		
		String adapter = "AGATCGGAAGAGCACACGTC"; // 20bp non-repetitive
		trimmer.addClippingSeq(trimmer.new IlluminaMediumClippingSeq(adapter), true, false);
		
		// Read: 100bp DNA + Adapter + Rest
		// Adapter in read has a mismatch in the middle.
		// Adapter: AGATCGGAAG A GCACACGTC
		// Mutated: AGATCGGAAG T GCACACGTC
		
		String dna = makeSequence(100);
		String adapterMut = "AGATCGGAAGTGCACACGTC"; 
		String rest = makeSequence(30);
		
		String seq = dna + adapterMut + rest;
		
		// Quality: High everywhere except at the mismatch.
		// Mismatch at index 100 + 10 = 110.
		String qualPrefix = makeQuality('I', 110);
		String qualMismatch = "#"; // Phred 35 (#) - 33 = 2. Penalty = 0.2.
		// Match score 0.6. 0.6 > 0.2, so it should merge.
		String qualSuffix = makeQuality('I', 39);
		
		String qual = qualPrefix + qualMismatch + qualSuffix;
		
		FastqRecord rec = new FastqRecord("head", seq, "", qual, 33);
		FastqRecord[] result = trimmer.processRecords(new FastqRecord[] { rec });
		
		assertNotNull(result);
		// Should clip at 100 because the low quality mismatch is bridged
		assertEquals(100, result[0].getSequence().length());
	}
	
	@Test
	public void testNoMergeHighQualityMismatch() {
		// Same setup, but the mismatch is Q40, penalty 4.0.
		// The alignment splits into 10 matches (6.02), the mismatch (-4.0) and 9 matches (5.42).
		// Bridging the mismatch still pays off: 6.02 - 4.0 + 5.42 = 7.44, more than either side alone.
		// 7.44 is below the threshold of 10, so the read is not clipped.
		
		Logger logger = mock(Logger.class);
		IlluminaClippingTrimmer trimmer = new IlluminaClippingTrimmer(logger, 2, 30, 10, 8, false);
		
		String adapter = "AGATCGGAAGAGCACACGTC"; 
		trimmer.addClippingSeq(trimmer.new IlluminaMediumClippingSeq(adapter), true, false);
		
		String dna = makeSequence(100);
		String adapterMut = "AGATCGGAAGTGCACACGTC"; 
		String rest = makeSequence(30);
		
		String seq = dna + adapterMut + rest;
		
		// High quality everywhere
		String qual = makeQuality('I', 150);
		
		FastqRecord rec = new FastqRecord("head", seq, "", qual, 33);
		FastqRecord[] result = trimmer.processRecords(new FastqRecord[] { rec });
		
		assertNotNull(result);
		assertEquals(150, result[0].getSequence().length());
	}

	// Issue #95. Two Q30 mismatch pairs split the adapter into match runs of 17, 8 and 17 bases,
	// giving blocks 10.24, -6, 4.82, -6, 10.24. The best contiguous score is the whole span, 13.29.
	// The old pairwise merge never bridged either gap (4.82 < 6) and returned 10.24.
	private static final String ISSUE95_ADAPTER = "TTTGAGCCCTATAGAGAGGACAGATATATCGATAACCAGGAGAGTC";
	private static final String ISSUE95_ADAPTER_MUT = "TTTGAGCCCTATAGAGAAAACAGATATCACGATAACCAGGAGAGTC";

	private FastqRecord[] clipIssue95Read(int minSequenceLikelihood) {
		IlluminaClippingTrimmer trimmer = new IlluminaClippingTrimmer(mock(Logger.class), 0, 30, minSequenceLikelihood, 8,
				false);
		trimmer.addClippingSeq(trimmer.new IlluminaLongClippingSeq(ISSUE95_ADAPTER), true, false);

		String seq = makeSequence(20) + ISSUE95_ADAPTER_MUT;
		FastqRecord rec = new FastqRecord("head", seq, "", makeQuality('?', seq.length()), 33);
		return trimmer.processRecords(new FastqRecord[] { rec });
	}

	@Test
	public void testMaximumRangeBridgesTwoGaps() {
		FastqRecord[] result = clipIssue95Read(12);

		assertNotNull(result[0]);
		assertEquals(20, result[0].getSequence().length());
	}

	@Test
	public void testMaximumRangeBelowThresholdKeepsRead() {
		// 13.29 < 14, so the read must survive untouched.
		FastqRecord[] result = clipIssue95Read(14);

		assertNotNull(result[0]);
		assertEquals(66, result[0].getSequence().length());
	}
}