// Derived from murelan, copyright 2026 tilk, and hgs_epure, FP Labs.
// Modifications copyright 2026 Daniil Demin. See README.md.
use super::problem::{NodeData, Problem};
use tig_challenges::vehicle_routing::*;

pub struct TigLoader;

impl TigLoader {
    pub fn load(challenge: &Challenge) -> Problem<'_> {
        let nb_nodes = challenge.num_nodes;
        let nb_vehicles = challenge.fleet_size;

        let mut node_data: Vec<NodeData> = (0..nb_nodes)
            .map(|i| NodeData {
                start_tw: challenge.ready_times[i],
                end_tw: challenge.due_times[i],
                service_time: if i == 0 { 0 } else { challenge.service_time },
                demand: challenge.demands[i],
            })
            .collect();

        // Intersect client windows with depot departure and return bounds.
        let depot_start = node_data[0].start_tw;
        let depot_end = node_data[0].end_tw;
        for i in 1..nb_nodes {
            let d0i = challenge.distance_matrix[0][i];
            let di0 = challenge.distance_matrix[i][0];
            let nd = &mut node_data[i];
            nd.start_tw = nd.start_tw.max(depot_start + d0i);
            nd.end_tw = nd.end_tw.min(depot_end - nd.service_time - di0);
            debug_assert!(
                nd.start_tw <= nd.end_tw,
                "Node {} has empty tightened TW: [{}, {}]",
                i,
                nd.start_tw,
                nd.end_tw
            );
        }

        let total_demand: i64 = challenge.demands.iter().map(|&d| d as i64).sum();
        let lb_vehicles = super::fleet_lower_bound(total_demand);
        let distance_matrix = Vec::new();
        // Root and induced Euclidean matrices are symmetric.
        let distance_matrix_transposed = Vec::new();
        Problem {
            borrowed: Some(&challenge.distance_matrix),
            seed: challenge.seed,
            nb_nodes,
            nb_vehicles,
            lb_vehicles,
            fixed_distance_offset: 0,
            node_positions: challenge.node_positions.clone(),
            max_capacity: challenge.max_capacity,
            distance_matrix,
            distance_matrix_transposed,
            node_data,
        }
    }
}
