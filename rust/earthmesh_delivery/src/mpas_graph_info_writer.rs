use rayon::prelude::*;
use std::fs;
use std::io::{self, Write};
use std::path::{Path, PathBuf};

const GRAPH_INFO_CHUNK_CELLS: usize = 65_536;
const GRAPH_INFO_BATCH_CHUNKS: usize = 32;

#[inline]
fn format_graph_header(n_cells: usize, interior_edges: usize) -> String {
    if interior_edges >= 1_000_000_000 {
        format!("{n_cells:10} {interior_edges}")
    } else {
        format!("{n_cells:10}{interior_edges:10}")
    }
}

#[inline]
fn push_width10_i32(buf: &mut Vec<u8>, value: i32) {
    if value <= 0 {
        let _ = write!(buf, "{value:10}");
        return;
    }
    let mut digits = [b' '; 10];
    let mut x = value as u32;
    let mut pos = 10;
    while x > 0 {
        pos -= 1;
        digits[pos] = b'0' + (x % 10) as u8;
        x /= 10;
    }
    buf.extend_from_slice(&digits);
}

/// Evidence report from writing `MOD_file_preprocess.F90:MPAS_info_Save` graph.info.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MpasGraphInfoWriteReport {
    pub output: PathBuf,
    pub n_cells_written: usize,
    pub interior_edges: usize,
    pub cells_with_boundary_edges: usize,
}

/// Write the METIS-style `graph.info` text produced by
/// `MOD_file_preprocess.F90:MPAS_info_Save`.
///
/// Inputs keep the compatibility placeholder row at Rust index `0`; only rows/edges
/// from index `1` onward are written or counted, matching Canonical `2:nCells`
/// and `2:nEdges` loops after internal placeholder-row removal.
pub fn write_mpas_graph_info(
    output: impl AsRef<Path>,
    max_edges: usize,
    cells_on_cell: &[Vec<i32>],
    cells_on_edge: &[[i32; 2]],
    n_edges_on_cell: &[i32],
) -> io::Result<MpasGraphInfoWriteReport> {
    write_mpas_graph_info_impl(
        output.as_ref(),
        max_edges,
        cells_on_cell,
        cells_on_edge,
        n_edges_on_cell,
    )
}

pub(crate) fn write_compact_mpas_graph_info(
    output: impl AsRef<Path>,
    max_edges: usize,
    cells_on_cell: &[[i32; 10]],
    cells_on_edge: &[[i32; 2]],
    n_edges_on_cell: &[i32],
) -> io::Result<MpasGraphInfoWriteReport> {
    write_mpas_graph_info_impl(
        output.as_ref(),
        max_edges,
        cells_on_cell,
        cells_on_edge,
        n_edges_on_cell,
    )
}

fn write_mpas_graph_info_impl<R: AsRef<[i32]> + Sync>(
    output: &Path,
    max_edges: usize,
    cells_on_cell: &[R],
    cells_on_edge: &[[i32; 2]],
    n_edges_on_cell: &[i32],
) -> io::Result<MpasGraphInfoWriteReport> {
    if max_edges == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "max_edges must be positive",
        ));
    }
    if cells_on_cell.is_empty() || cells_on_edge.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "MPAS graph info inputs must include the compatibility placeholder row",
        ));
    }
    if cells_on_cell.len() != n_edges_on_cell.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "n_edges_on_cell length {} must match cells_on_cell length {}",
                n_edges_on_cell.len(),
                cells_on_cell.len()
            ),
        ));
    }
    if let Some((idx, row)) = cells_on_cell
        .par_iter()
        .enumerate()
        .find_first(|(_, row)| row.as_ref().len() < max_edges)
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "cells_on_cell row {idx} width {} must be at least max_edges {max_edges}",
                row.as_ref().len()
            ),
        ));
    }
    if n_edges_on_cell.par_iter().any(|&value| value < 0) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "n_edges_on_cell values must be non-negative",
        ));
    }

    let n_edges_on_cell_usize = n_edges_on_cell
        .par_iter()
        .enumerate()
        .map(|(idx, &value)| {
            let count = usize::try_from(value).map_err(|_| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("n_edges_on_cell row {idx} is out of range"),
                )
            })?;
            if count > max_edges {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("n_edges_on_cell row {idx} exceeds max_edges {max_edges}"),
                ));
            }
            Ok(count)
        })
        .collect::<io::Result<Vec<_>>>()?;

    let interior_edges = cells_on_edge[1..]
        .par_iter()
        .filter(|edge| edge[0] != 0 && edge[1] != 0)
        .count();
    crate::ensure_parent_dir(output)?;
    let mut file = io::BufWriter::with_capacity(8 * 1024 * 1024, fs::File::create(output)?);
    writeln!(
        file,
        "{}",
        format_graph_header(cells_on_cell.len() - 1, interior_edges)
    )?;

    let mut cells_with_boundary_edges = 0;
    let phys_cells = &cells_on_cell[1..];
    let phys_counts = &n_edges_on_cell_usize[1..];
    let batch_cells = GRAPH_INFO_CHUNK_CELLS * GRAPH_INFO_BATCH_CHUNKS;
    for batch_start in (0..phys_cells.len()).step_by(batch_cells) {
        let batch_end = (batch_start + batch_cells).min(phys_cells.len());
        let formatted_chunks: Vec<(Vec<u8>, usize)> = phys_cells[batch_start..batch_end]
            .par_chunks(GRAPH_INFO_CHUNK_CELLS)
            .zip(phys_counts[batch_start..batch_end].par_chunks(GRAPH_INFO_CHUNK_CELLS))
            .map(|(chunk_rows, chunk_counts)| {
                let mut buf = Vec::with_capacity(chunk_rows.len() * 64);
                let mut boundary_cells = 0usize;
                for (row, &expected_edges) in chunk_rows.iter().zip(chunk_counts) {
                    let mut written_neighbors = 0usize;
                    for &neighbor in row.as_ref().iter().take(expected_edges) {
                        if neighbor > 0 {
                            if written_neighbors > 0 && neighbor >= 1_000_000_000 {
                                buf.push(b' ');
                            }
                            push_width10_i32(&mut buf, neighbor);
                            written_neighbors += 1;
                        }
                    }
                    buf.push(b'\n');
                    if written_neighbors < expected_edges {
                        boundary_cells += 1;
                    }
                }
                (buf, boundary_cells)
            })
            .collect();
        for (buf, boundary_cells) in formatted_chunks {
            file.write_all(&buf)?;
            cells_with_boundary_edges += boundary_cells;
        }
    }
    file.flush()?;

    Ok(MpasGraphInfoWriteReport {
        output: output.to_path_buf(),
        n_cells_written: cells_on_cell.len() - 1,
        interior_edges,
        cells_with_boundary_edges,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::time::{SystemTime, UNIX_EPOCH};

    #[test]
    fn push_width10_i32_matches_std_format() {
        for value in [1, 9, 10, 99, 123456, 999_999_999, 1_000_000_000, i32::MAX] {
            let mut buf = Vec::new();
            push_width10_i32(&mut buf, value);
            assert_eq!(
                String::from_utf8(buf).unwrap(),
                format!("{value:10}"),
                "mismatch for {value}"
            );
        }
    }

    #[test]
    fn parallel_write_mpas_graph_info_matches_reference_bytes() {
        let dir = std::env::temp_dir().join(format!(
            "earthmesh_graph_info_test_{}_{}",
            std::process::id(),
            SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .unwrap_or_default()
                .as_nanos()
        ));
        let path = dir.join("graph.info");
        let cells_on_cell = vec![
            vec![0; 10],
            vec![2, 3, 4, 5, 6, 0, 0, 0, 0, 0],
            vec![1, 3, 0, 5, 6, 7, 0, 0, 0, 0],
        ];
        let n_edges_on_cell = vec![0, 5, 6];
        let cells_on_edge = vec![[0, 0], [1, 2], [2, 3], [0, 3]];
        let report =
            write_mpas_graph_info(&path, 10, &cells_on_cell, &cells_on_edge, &n_edges_on_cell)
                .unwrap();
        assert_eq!(report.n_cells_written, 2);
        assert_eq!(report.interior_edges, 2);
        assert_eq!(report.cells_with_boundary_edges, 1);
        let written = fs::read_to_string(&path).unwrap();
        let expected = format!(
            "{:10}{:10}\n{:10}{:10}{:10}{:10}{:10}\n{:10}{:10}{:10}{:10}{:10}\n",
            2, 2, 2, 3, 4, 5, 6, 1, 3, 5, 6, 7
        );
        assert_eq!(written, expected);
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn header_and_neighbors_preserve_whitespace_at_billion_scale() {
        assert_eq!(format_graph_header(2, 2), format!("{:10}{:10}", 2, 2));
        assert_eq!(
            format_graph_header(214_028_686, 642_086_052),
            format!("{:10}{:10}", 214_028_686usize, 642_086_052usize)
        );
        let billion_header = format_graph_header(350_000_000, 1_050_000_000);
        assert_eq!(
            billion_header
                .split_whitespace()
                .map(|s| s.parse::<usize>().unwrap())
                .collect::<Vec<_>>(),
            vec![350_000_000, 1_050_000_000]
        );

        let dir = std::env::temp_dir().join(format!(
            "earthmesh_graph_info_billion_test_{}",
            std::process::id()
        ));
        let path = dir.join("graph.info");
        let cells_on_cell = vec![
            vec![0; 10],
            vec![1_000_000_000, i32::MAX, 42, 0, 0, 0, 0, 0, 0, 0],
        ];
        let n_edges_on_cell = vec![0, 3];
        let cells_on_edge = vec![[0, 0], [1, 2]];
        write_mpas_graph_info(&path, 10, &cells_on_cell, &cells_on_edge, &n_edges_on_cell).unwrap();
        let written = fs::read_to_string(&path).unwrap();
        let mut lines = written.lines();
        assert_eq!(lines.next().unwrap(), format!("{:10}{:10}", 1, 1));
        let tokens: Vec<i32> = lines
            .next()
            .unwrap()
            .split_whitespace()
            .map(|tok| tok.parse::<i32>().unwrap())
            .collect();
        assert_eq!(tokens, vec![1_000_000_000, i32::MAX, 42]);
        fs::remove_dir_all(&dir).unwrap();
    }
}
