package org.usadellab.trimmomatic;

import static org.junit.jupiter.api.Assertions.assertDoesNotThrow;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;

import java.io.BufferedWriter;
import java.io.File;
import java.io.FileWriter;
import java.nio.file.Path;

import org.junit.jupiter.api.Timeout;
import org.junit.jupiter.api.Timeout.ThreadMode;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import org.usadellab.trimmomatic.threading.parser.Parser;
import org.usadellab.trimmomatic.trim.Trimmer;
import org.usadellab.trimmomatic.util.Logger;

/**
 * PE inputs with different numbers of reads must stop the run with an error, even without
 * -validatePairs. Before, the threaded parsers (threads > 1) waited forever for the ended side,
 * and the serial parser (threads = 1) dropped the longer input's extra reads and exited 0.
 *
 * The timeouts run the test in a separate thread so a hang fails the test: with the default
 * mode JUnit interrupts the test thread and then waits for it, and closing the pipeline after
 * the interrupt blocks on the stuck background threads.
 */
public class TrimmomaticPEUnequalReadCountsTest {

	// Enough reads that the longer input still has a block left after the shorter one ended.
	private static final int MULTI_BLOCK = Parser.BLOCK_MAX_RECORDS + 10;

	@TempDir
	Path tempDir;

	private File writeFastq(String filename, int mate, int reads) throws Exception {
		File f = tempDir.resolve(filename).toFile();
		try (BufferedWriter bw = new BufferedWriter(new FileWriter(f))) {
			for (int i = 0; i < reads; i++)
				bw.write("@read" + i + "/" + mate + "\nACGTACGTAC\n+\nIIIIIIIIII\n");
		}
		return f;
	}

	private void run(File r1, File r2, int threads) throws Exception {
		TrimmomaticPE tm = new TrimmomaticPE(new Logger(false, false, false));
		tm.process(r1, r2, false, tempDir.resolve("1P.fq").toFile(), tempDir.resolve("1U.fq").toFile(),
				tempDir.resolve("2P.fq").toFile(), tempDir.resolve("2U.fq").toFile(), new Trimmer[0], 33, null, null,
				false, null, null, threads, false, 0);
	}

	@ParameterizedTest
	@ValueSource(ints = { 1, 3 })
	@Timeout(value = 30, threadMode = ThreadMode.SEPARATE_THREAD)
	public void testShorterForwardFails(int threads) throws Exception {
		File r1 = writeFastq("r1.fq", 1, 10);
		File r2 = writeFastq("r2.fq", 2, MULTI_BLOCK);

		RuntimeException ex = assertThrows(RuntimeException.class, () -> run(r1, r2, threads));
		assertEquals("Input files have different numbers of reads: the forward (R1) input ended after 10 reads, "
				+ "the reverse (R2) input has more", ex.getMessage());
	}

	@ParameterizedTest
	@ValueSource(ints = { 1, 3 })
	@Timeout(value = 30, threadMode = ThreadMode.SEPARATE_THREAD)
	public void testShorterReverseFails(int threads) throws Exception {
		File r1 = writeFastq("r1.fq", 1, MULTI_BLOCK);
		File r2 = writeFastq("r2.fq", 2, 10);

		RuntimeException ex = assertThrows(RuntimeException.class, () -> run(r1, r2, threads));
		assertEquals("Input files have different numbers of reads: the reverse (R2) input ended after 10 reads, "
				+ "the forward (R1) input has more", ex.getMessage());
	}

	@ParameterizedTest
	@ValueSource(ints = { 1, 3 })
	@Timeout(value = 30, threadMode = ThreadMode.SEPARATE_THREAD)
	public void testExtraReadsInLastBlockFail(int threads) throws Exception {
		// Both inputs fit in one block, so both end on the same pass.
		File r1 = writeFastq("r1.fq", 1, 3);
		File r2 = writeFastq("r2.fq", 2, 2);

		RuntimeException ex = assertThrows(RuntimeException.class, () -> run(r1, r2, threads));
		assertEquals("Input files have different numbers of reads: the forward (R1) input has 3 reads, "
				+ "the reverse (R2) input has 2", ex.getMessage());
	}

	@ParameterizedTest
	@ValueSource(ints = { 1, 3 })
	@Timeout(value = 30, threadMode = ThreadMode.SEPARATE_THREAD)
	public void testEqualMultiBlockPasses(int threads) throws Exception {
		File r1 = writeFastq("r1.fq", 1, MULTI_BLOCK);
		File r2 = writeFastq("r2.fq", 2, MULTI_BLOCK);

		assertDoesNotThrow(() -> run(r1, r2, threads));
	}
}
