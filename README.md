# Laberintos de Cayley

Visualizador interactivo para explorar conceptos de algebra de grupos mediante grafos de Cayley.

La app permite recorrer elementos de distintos grupos finitos, estudiar subgrupos, cosets y ver teoremas en accion de forma visual.

## Demo local

Este proyecto no requiere build ni dependencias.

1. Abre `laberintos-de-cayley.html` en tu navegador.
2. Interactua con los paneles laterales y el grafo central.

Opcional (VS Code): usar la extension Live Server para recarga automatica.

## Funcionalidades

- Seleccion de grupos predefinidos (ciclicos, productos directos y dihedrales).
- Movimiento por generadores y sus inversos.
- Construccion de palabra de grupo paso a paso.
- Modo desafio con objetivo aleatorio.
- Exploracion de subgrupos y opcion de exploracion cerrada en `H`.
- Visualizacion de cosets izquierdos y derechos.
- Panel de homomorfismos (para grupos abelianos en esta version).
- Tarjetas de teoremas: Lagrange, normalidad, Cayley, CRT e isomorfismo.

## Estructura del proyecto

- `laberintos-de-cayley.html`: estructura de la interfaz.
- `style.css`: estilos visuales de la aplicacion.
- `main.js`: logica de grupos, renderizado e interaccion.

## Tecnologias

- HTML5
- CSS3
- JavaScript (Vanilla)
- SVG para el grafo


## Autores

Juan Sebastián Leguizamón <br>
Juan David Castro Castillo 
