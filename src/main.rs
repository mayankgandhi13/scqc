use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Write};

struct Cell {
    barcode: String,
    n_umis: u32,
    n_genes: u32,
    pct_mito: f64,
}

fn passes_qc(cell: &Cell) -> bool {
    cell.n_umis >= 500 && cell.n_genes >= 200 && cell.pct_mito <= 20.0
}

fn read_lines(path: &str) -> Vec<String> {
    let file = File::open(path).expect(&format!("Could not open {}", path));
    BufReader::new(file)
        .lines()
        .map(|l| l.expect("Could not read line"))
        .collect()
}

fn write_histogram(values: &[u32], path: &str, bin_size: u32) {
    let max_val = *values.iter().max().unwrap_or(&0);
    let mut bins: HashMap<u32, u32> = HashMap::new();

    for &v in values {
        let bin = (v / bin_size) * bin_size;
        *bins.entry(bin).or_insert(0) += 1;
    }

    let mut file = File::create(path).expect("Could not create histogram file");
    writeln!(file, "bin_start\tcount").unwrap();

    let mut sorted_bins: Vec<u32> = bins.keys().cloned().collect();
    sorted_bins.sort();

    for bin in sorted_bins {
        writeln!(file, "{}\t{}", bin, bins[&bin]).unwrap();
    }

    println!("Histogram written to {} (max value: {})", path, max_val);
}

fn median(values: &mut Vec<f64>) -> f64 {
    values.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let mid = values.len() / 2;
    if values.len() % 2 == 0 {
        (values[mid - 1] + values[mid]) / 2.0
    } else {
        values[mid]
    }
}

fn mad(values: &[f64], med: f64) -> f64 {
    let mut deviations: Vec<f64> = values.iter().map(|v| (v - med).abs()).collect();
    median(&mut deviations)
}

fn is_doublet(cell: &Cell, med: f64, mad_val: f64, threshold: f64) -> bool {
    cell.n_umis as f64 > med + threshold * mad_val
}

fn main() {
    // 1. Read barcodes
    let barcodes: Vec<String> = read_lines(
        "data/filtered_gene_bc_matrices/hg19/barcodes.tsv"
    )
    .into_iter()
    .filter(|l| !l.is_empty())
    .collect();

    // 2. Read genes
    let genes: Vec<String> = read_lines(
        "data/filtered_gene_bc_matrices/hg19/genes.tsv"
    )
    .into_iter()
    .filter(|l| !l.is_empty())
    .map(|l| {
        let parts: Vec<&str> = l.splitn(2, '\t').collect();
        parts.get(1).unwrap_or(&"").to_string()
    })
    .collect();

    // 3. Mark mitochondrial genes (MT- prefix)
    let is_mito: Vec<bool> = genes.iter().map(|g| g.starts_with("MT-")).collect();

    println!("Barcodes loaded: {}", barcodes.len());
    println!("Genes loaded:    {}", genes.len());
    println!(
        "Mito genes:      {}",
        is_mito.iter().filter(|&&m| m).count()
    );

    // 4. Parse MTX and accumulate per-cell metrics
    let mut n_umis: HashMap<usize, u32> = HashMap::new();
    let mut n_genes: HashMap<usize, u32> = HashMap::new();
    let mut mito_umis: HashMap<usize, u32> = HashMap::new();

    let mtx_lines = read_lines("data/filtered_gene_bc_matrices/hg19/matrix.mtx");

    for line in mtx_lines.iter().skip(3) {
        if line.starts_with('%') {
            continue;
        }
        let parts: Vec<&str> = line.split_whitespace().collect();
        if parts.len() < 3 {
            continue;
        }

        let gene_idx: usize = parts[0].parse::<usize>().unwrap() - 1;
        let cell_idx: usize = parts[1].parse::<usize>().unwrap() - 1;
        let count: u32 = parts[2].parse::<f64>().unwrap() as u32;

        *n_umis.entry(cell_idx).or_insert(0) += count;
        *n_genes.entry(cell_idx).or_insert(0) += 1;
        if is_mito[gene_idx] {
            *mito_umis.entry(cell_idx).or_insert(0) += count;
        }
    }

    // 5. Build Cell structs
    let cells: Vec<Cell> = barcodes
        .iter()
        .enumerate()
        .map(|(i, barcode)| {
            let umis = *n_umis.get(&i).unwrap_or(&0);
            let genes = *n_genes.get(&i).unwrap_or(&0);
            let mito = *mito_umis.get(&i).unwrap_or(&0);
            let pct_mito = if umis > 0 {
                mito as f64 / umis as f64 * 100.0
            } else {
                0.0
            };
            Cell {
                barcode: barcode.clone(),
                n_umis: umis,
                n_genes: genes,
                pct_mito,
            }
        })
        .collect();

    // 6. QC filtering
    let passing: Vec<&Cell> = cells.iter().filter(|c| passes_qc(c)).collect();
    let failing: Vec<&Cell> = cells.iter().filter(|c| !passes_qc(c)).collect();

    // 7. Print summary
    println!("\n{:<24} {:>8} {:>8} {:>8} {:>6}", "Barcode", "nUMIs", "nGenes", "%Mito", "QC");
    println!("{}", "-".repeat(58));
    for cell in cells.iter().take(20) {
        let status = if passes_qc(cell) { "PASS" } else { "FAIL" };
        println!(
            "{:<24} {:>8} {:>8} {:>8.2} {:>6}",
            cell.barcode, cell.n_umis, cell.n_genes, cell.pct_mito, status
        );
    }

    println!("\n(showing first 20 cells)");
    println!("\nTotal cells:  {}", cells.len());
    println!("Passing QC:   {}", passing.len());
    println!("Failing QC:   {}", failing.len());

    let mean_umis = passing.iter().map(|c| c.n_umis as f64).sum::<f64>() / passing.len() as f64;
    let mean_genes = passing.iter().map(|c| c.n_genes as f64).sum::<f64>() / passing.len() as f64;
    println!("Mean nUMIs (passing):  {:.1}", mean_umis);
    println!("Mean nGenes (passing): {:.1}", mean_genes);

    // 8. Write passing cells
    let mut out = File::create("data/qc_passing_pbmc.tsv").expect("Could not create output");
    writeln!(out, "barcode\tn_umis\tn_genes\tpct_mito").unwrap();
    for cell in &passing {
        writeln!(
            out,
            "{}\t{}\t{}\t{:.2}",
            cell.barcode, cell.n_umis, cell.n_genes, cell.pct_mito
        )
        .unwrap();
    }
    println!("\nPassing cells written to data/qc_passing_pbmc.tsv");

    // 9. Doublet flagging
    let umi_values: Vec<f64> = cells.iter().map(|c| c.n_umis as f64).collect();
    let med = median(&mut umi_values.clone());
    let mad_val = mad(&umi_values, med);
    let threshold = 3.0;

    let doublets: Vec<&Cell> = cells
        .iter()
        .filter(|c| is_doublet(c, med, mad_val, threshold))
        .collect();

    println!("\n--- Doublet Flagging ---");
    println!("Median nUMIs: {:.1}", med);
    println!("MAD:          {:.1}", mad_val);
    println!("Threshold:    median + {} * MAD = {:.1}", threshold, med + threshold * mad_val);
    println!("Flagged as potential doublets: {}", doublets.len());
    println!("\n{:<24} {:>8} {:>8}", "Barcode", "nUMIs", "nGenes");
    println!("{}", "-".repeat(44));
    for cell in &doublets {
        println!("{:<24} {:>8} {:>8}", cell.barcode, cell.n_umis, cell.n_genes);
    }

    // Write doublets to file
    let mut dbl_out = File::create("data/doublets_flagged.tsv").expect("Could not create doublets file");
    writeln!(dbl_out, "barcode\tn_umis\tn_genes\tpct_mito").unwrap();
    for cell in &doublets {
        writeln!(dbl_out, "{}\t{}\t{}\t{:.2}", cell.barcode, cell.n_umis, cell.n_genes, cell.pct_mito).unwrap();
    }
    println!("\nDoublets written to data/doublets_flagged.tsv");

    // 10. Write histograms
    let all_umis: Vec<u32> = cells.iter().map(|c| c.n_umis).collect();
    let all_genes: Vec<u32> = cells.iter().map(|c| c.n_genes).collect();

    write_histogram(&all_umis, "data/hist_umis.tsv", 200);
    write_histogram(&all_genes, "data/hist_genes.tsv", 50);

}