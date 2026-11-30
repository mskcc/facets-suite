hrdloh_segments = function() {
    data.frame(
        chrom = c(1, 1, 2, 2),
        start = c(0, 20e6, 0, 25e6),
        end = c(20e6, 40e6, 25e6, 50e6),
        tcn = 2, lcn = c(0, 1, 0, 1), cf = 1,
        tcn.em = 2, lcn.em = c(0, 1, 0, 1), cf.em = 1
    )
}

hrdloh_deleted_chromosome = function(chrom = 19, copies = 0, size = 30e6) {
    data.frame(
        chrom = chrom, start = 0, end = size,
        tcn = copies, lcn = 0, cf = 1,
        tcn.em = copies, lcn.em = 0, cf.em = 1
    )
}

test_that('hrd-loh counts focal LOH without whole-chromosome losses', {
    for (algorithm in c('em', 'cncf')) {
        expect_equal(calculate_hrdloh(hrdloh_segments(), 2, algorithm)$hrd_loh, 2)
    }
})

test_that('a homozygously deleted chromosome preserves other HRD-LOH segments', {
    segs = rbind(hrdloh_segments(), hrdloh_deleted_chromosome())
    for (algorithm in c('em', 'cncf')) {
        expect_equal(calculate_hrdloh(segs, 2, algorithm)$hrd_loh, 2)
    }
})

test_that('a whole-chromosome loss below the size cutoff preserves other LOH', {
    segs = rbind(hrdloh_segments(), hrdloh_deleted_chromosome(copies = 1, size = 10e6))
    for (algorithm in c('em', 'cncf')) {
        expect_equal(calculate_hrdloh(segs, 2, algorithm)$hrd_loh, 2)
    }
})

test_that('whole-chromosome losses are excluded while focal LOH is retained', {
    segs = rbind(hrdloh_segments(), hrdloh_deleted_chromosome(),
                 hrdloh_deleted_chromosome(chrom = 20, copies = 1))
    for (algorithm in c('em', 'cncf')) {
        expect_equal(calculate_hrdloh(segs, 2, algorithm)$hrd_loh, 2)
        expect_equal(calculate_hrdloh(segs[segs$chrom >= 19, ], 2, algorithm)$hrd_loh, 0)
    }
})

test_that('hrd-loh returns zero when no eligible LOH remains', {
    segs = hrdloh_segments()
    segs$lcn = segs$lcn.em = 1
    segs = rbind(segs, hrdloh_deleted_chromosome())
    for (algorithm in c('em', 'cncf')) {
        expect_equal(calculate_hrdloh(segs, 2, algorithm)$hrd_loh, 0)
    }
})

test_that('hrd-loh keeps its strict 15-Mb size cutoff', {
    segs = hrdloh_segments()
    segs$end[1] = 15e6
    segs$end[3] = 15e6 + 1
    segs = rbind(segs, hrdloh_deleted_chromosome())
    for (algorithm in c('em', 'cncf')) {
        expect_equal(calculate_hrdloh(segs, 2, algorithm)$hrd_loh, 1)
    }
})
